"""Capture inert QEMU/KVM capability and boot boundaries on the selected runner."""
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shlex
import stat
import subprocess
import sys
from time import monotonic_ns


BOOT = Path("/proc/sys/kernel/random/boot_id")
QEMU = Path("/usr/bin/qemu-system-x86_64")
PACKAGE = "qemu-system-x86"


def require(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def save(path, data):
    with path.open("xb") as stream:
        stream.write(data)
        stream.flush()
        os.fsync(stream.fileno())
    require(path.read_bytes() == data, f"capture changed: {path.name}")


def save_json(path, value):
    save(path, (json.dumps(value, sort_keys=True) + "\n").encode("ascii"))


def boot_id():
    result = BOOT.read_text(encoding="ascii").strip()
    require(re.fullmatch(r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}", result),
            "invalid boot ID")
    return result


def command(evidence, name, argv, timeout=25):
    result = subprocess.run(argv, stdin=subprocess.DEVNULL, capture_output=True, timeout=timeout)
    save(evidence / (name + ".stdout"), result.stdout)
    save(evidence / (name + ".stderr"), result.stderr)
    require(result.returncode == 0, f"{name} exited {result.returncode}")
    return result.stdout.decode("ascii")


def installation_plan(output, allowed):
    require(not re.search(r"(?m)^(Remv |Inst [^ ]+ \[)", output),
            "package plan alters an installed package")
    summary = re.search(r"(?m)^0 upgraded, ([0-9]+) newly installed, 0 to remove", output)
    changes = [re.match(r"^Inst ([^ ]+) \(([^ ]+)", line)
               for line in output.splitlines() if line.startswith("Inst ")]
    require(summary and int(summary[1]) == len(changes) and all(changes),
            "package plan is incomplete")
    additions = {match[1]: match[2] for match in changes}
    require(len(additions) == len(changes)
            and all(allowed.get(name) == version for name, version in additions.items()),
            "unreviewed package or dependency version")
    return additions


def installed_packages(output):
    rows = [line.split("\t") for line in output.splitlines()]
    packages = {name: version for name, version in rows}
    require(len(packages) == len(rows), "duplicate installed package record")
    return packages


def query_package_db():
    return ["/usr/bin/dpkg-query", "-W", "-f=${Package}\\t${Version}\\n"]


def verify_installation(arguments):
    # APT's version-one pre-install protocol supplies the real .deb paths,
    # before calling dpkg. Abort on a different plan or any installed target.
    expected = dict(argument.split("=", 1) for argument in arguments)
    require(len(expected) == len(arguments) and PACKAGE in expected, "invalid hook package list")
    actual = {}
    for line in sys.stdin:
        path = Path(line.rstrip("\n"))
        require(path.is_absolute() and path.suffix == ".deb" and path.is_file(),
                "invalid APT pre-install input")
        fields = subprocess.check_output(
            ["/usr/bin/dpkg-deb", "-f", path, "Package", "Version", "Architecture"],
            text=True, timeout=10).splitlines()
        require(len(fields) == 3 and fields[0].startswith("Package: ")
                and fields[1].startswith("Version: ") and fields[2] in ("Architecture: amd64", "Architecture: all"),
                "unexpected package metadata")
        name = fields[0].removeprefix("Package: ")
        require(name not in actual, "duplicate package in APT pre-install input")
        actual[name] = fields[1].removeprefix("Version: ")
    require(actual == expected, "APT actual transaction differs from pinned plan")
    installed = installed_packages(subprocess.check_output(query_package_db(), text=True, timeout=10))
    require(set(installed).isdisjoint(actual), "APT actual transaction would change an installed package")
    print("P16 APT pre-install transaction verified", json.dumps(actual, sort_keys=True), flush=True)


def scope_for(evidence):
    attempt = json.loads((evidence / "attempt.json").read_bytes())
    scope = {
        "repository": attempt["repo"], "ref": attempt["ref"], "head": attempt["head"],
        "run_id": attempt["run_id"], "run_attempt": int(attempt["run_attempt"]),
        "check_run_id": attempt["check_run_id"], "pick": int(attempt["pick"]),
        "runner": attempt["runner"],
    }
    require(scope["repository"] == os.environ["GITHUB_REPOSITORY"]
            and scope["head"] == os.environ["GITHUB_SHA"]
            and scope["run_id"] == os.environ["GITHUB_RUN_ID"]
            and scope["ref"] == os.environ["GITHUB_REF"]
            and str(scope["run_attempt"]) == os.environ["GITHUB_RUN_ATTEMPT"] == "1",
            "capture scope mismatch")
    return scope


def capture(evidence, selection_path):
    scope = scope_for(evidence)
    started_boot = boot_id()
    save_json(evidence / "opening.json",
              dict(scope=scope, boot_id=started_boot, cpu_verdict="MATCH", observed_ns=monotonic_ns()))
    selection_bytes = selection_path.read_bytes()
    selection = json.loads(selection_bytes)
    for name, expected in selection["storage_sources"].items():
        path = selection_path.parent / name
        require(sha256(path.read_bytes()).hexdigest() == expected, f"source pin mismatch: {name}")
    version = selection["qemu_package_version"]
    require(stat.S_ISCHR(Path("/dev/kvm").stat().st_mode), "KVM character device unavailable")
    kvm_code = (
        'import fcntl, os, stat; fd = os.open("/dev/kvm", os.O_RDWR | os.O_CLOEXEC); '
        'assert stat.S_ISCHR(os.fstat(fd).st_mode); print(fcntl.ioctl(fd, 0xAE00, 0)); os.close(fd)'
    )
    kvm = command(evidence, "kvm-api", ["/usr/bin/sudo", "-n", "--", "/usr/bin/python3",
                                       "-I", "-S", "-B", "-c", kvm_code])
    require(kvm == "12\n", "unexpected KVM API version")
    if not QEMU.exists():
        apt = ["/usr/bin/sudo", "-n", "--", "/usr/bin/env", "DEBIAN_FRONTEND=noninteractive",
               "LC_ALL=C", "/usr/bin/apt-get"]
        command(evidence, "apt-update", apt + ["-o", "APT::Update::Error-Mode=any",
                                               "-o", "Acquire::Retries=0", "update"], 120)
        install = ["--no-remove", "--no-install-recommends", "install"]
        allowed = selection["allowed_additions"]
        planned = command(evidence, "apt-plan", apt + ["-s"] + install + [f"{PACKAGE}={version}"])
        additions = installation_plan(planned, allowed)
        require(additions.get(PACKAGE) == version, "pinned QEMU missing from package plan")
        exact = [f"{name}={added}" for name, added in sorted(additions.items())]
        pinned = command(evidence, "apt-pinned-plan", apt + ["-s"] + install + exact)
        require(installation_plan(pinned, allowed) == additions, "pinned package plan differs")
        query = query_package_db()
        before = installed_packages(command(evidence, "packages-before", query))
        require(set(before).isdisjoint(additions), "planned addition already installed")
        hook = shlex.join(["/usr/bin/python3", "-I", "-S", "-B", str(Path(__file__).resolve()),
                           "verify-installation", *exact])
        result = command(evidence, "apt-install",
                         apt + ["-y", "-o", "Acquire::Retries=0", "-o", "DPkg::Lock::Timeout=0",
                                "-o", "DPkg::Pre-Install-Pkgs::=" + hook] + install + exact, 150)
        require("P16 APT pre-install transaction verified " in result, "missing APT hook evidence")
        after = installed_packages(command(evidence, "packages-after", query))
        require(after == (before | additions), "installed package transaction differed from plan")
    package = command(evidence, "qemu-package", ["/usr/bin/dpkg-query", "-W", "-f=${Version}\\n", PACKAGE])
    require(package == version + "\n", "QEMU package version changed")
    binary_digest = sha256(QEMU.read_bytes()).hexdigest()
    require(binary_digest == selection["qemu_binary_sha256"], "QEMU executable hash mismatch")
    command(evidence, "qemu-version", [str(QEMU), "--version"])
    accelerators = command(evidence, "qemu-accelerators", [str(QEMU), "-accel", "help"])
    require("kvm" in accelerators.splitlines(), "QEMU KVM accelerator unavailable")
    require(sha256(QEMU.read_bytes()).hexdigest() == binary_digest, "QEMU executable changed")
    require(boot_id() == started_boot, "boot changed during capability capture")
    save(evidence / "inventory.json", selection_bytes)
    save_json(evidence / "capability.json",
              dict(scope=scope, boot_id=started_boot, observed_ns=monotonic_ns(),
                   observed_inventory_sha256=sha256(selection_bytes).hexdigest(),
                   qemu_binary_sha256=binary_digest, qemu_accel_help_exit_code=0,
                   qemu_accel_help_stdout=accelerators, kvm_api_version=int(kvm)))


def close(evidence):
    scope = scope_for(evidence)
    opening = json.loads((evidence / "opening.json").read_bytes())
    capability = json.loads((evidence / "capability.json").read_bytes())
    cleanup = json.loads((evidence / "cleanup.json").read_bytes())
    boot = boot_id()
    observed = monotonic_ns()
    require(opening["scope"] == capability["scope"] == scope
            and opening["boot_id"] == capability["boot_id"] == cleanup["scope"]["boot_id"] == boot,
            "opening, capability, cleanup and closing boot do not match")
    require(type(cleanup["exit_code"]) is int and cleanup["exit_code"] == 0
            and opening["observed_ns"] < capability["observed_ns"] < cleanup["step_entered_ns"]
            <= cleanup["observed_ns"] < observed, "capability and storage evidence out of order")
    save_json(evidence / "closing.json", dict(scope=scope, boot_id=boot, observed_ns=observed))


if __name__ == "__main__":
    action, path, *tail = sys.argv[1:]
    if action == "verify-installation":
        verify_installation([path, *tail])
    elif action == "capture" and len(tail) == 1:
        capture(Path(path), Path(tail[0]))
    elif action == "close" and not tail:
        close(Path(path))
    else:
        raise SystemExit("expected capture or close and an evidence directory")

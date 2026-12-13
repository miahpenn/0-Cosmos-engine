"""One boot, one reservation, one signed release. See issue #644 for wire format."""
import io
import json
import multiprocessing as mp
import os
from pathlib import Path
import platform
import secrets
import shutil
import sys
import time
import types
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TEMP = Path(os.environ["RUNNER_TEMP"]).resolve()
OUT = TEMP / "q3a-evidence"
DB = OUT / "runs.sqlite"
sys.path.insert(0, str(HERE))
from live_plan import build_plan, encode, require, sha, NUMPY_PIN, READER_FILES
from live_mailbox import Mailbox
from signed_supervisor import Verifier, expected_approval, await_and_release

KEY = "f78425e8d4e473b48d8e607e07b7846b66f72541f284d233b8c38171fd8843f5"
R6 = "574fdf57224878baab5f215b1dc2ea4ce60f9d1f2c06a5bda1017095f1f6eae2"
ORIGINAL = "6b1519dc058cf6e8df784150544a4929eb4b68199e63895d8be81793d593cfce"
INDEX = "badfa9c6c8d0666fbb19caff1a2c02229525ffca9abf473cd7a46a4a8f82dd83"
NODE = Path(shutil.which("node")).resolve()
TRIGGER = HERE / "bootstrap-644-07.json"


def module(name, path, raw):
    require(name not in sys.modules, "unexpected module " + name)
    mod = sys.modules[name] = types.ModuleType(name)
    mod.__file__ = str(path)
    exec(compile(raw, str(path), "exec"), vars(mod))
    return mod


def checked(raw, pin):
    require(sha(raw) == pin, "local input digest mismatch")
    return raw


def prepare():
    trigger = json.loads(TRIGGER.read_bytes())
    template = json.loads((HERE / "q3a-live-plan-template.json").read_bytes())
    require((HERE / "finch-public-key.txt").read_text().strip() == KEY, "enrollment")
    bundle = checked((TEMP / "inputs.zip").read_bytes(), trigger["sha256"])
    with ZipFile(io.BytesIO(bundle)) as z:
        names = {"r6.zip", "original.md", "index.json", "adapter_zip", "engine", "gate",
                 "oracle", "pin", "spec"}
        require(set(z.namelist()) == names and len(z.namelist()) == len(names)
                and sum(i.file_size for i in z.infolist()) <= 128 << 20, "input inventory")
        archive = checked(z.read("r6.zip"), R6)
        original = checked(z.read("original.md"), ORIGINAL)
        index = checked(z.read("index.json"), INDEX)
        assets = {k: z.read(k) for k in names - {"r6.zip", "original.md", "index.json"}}

    support = {}
    with ZipFile(io.BytesIO(archive)) as r:
        for name, filename in (("launch5", "launch5"), ("candidate", "candidate_r2"),
                               ("held", "held"), ("held4", "held4")):
            raw = r.read("q3a-plan-r6/code/" + filename + ".py")
            # launch5 hashes __file__ at import. Give it the exact verified bytes.
            path = TEMP / (filename + ".py")
            if not path.exists():
                with path.open("xb") as f:
                    f.write(raw)
            checked(path.read_bytes(), sha(raw))
            module(name, path, raw)
            if name != "launch5":
                support[name] = sha(raw)
        c = sys.modules["candidate"]
        refs = {n: {k: checked(r.read(f"q3a-plan-r6/ref/{n}/{k}"), pin)
                    for k, pin in pins.items()} for n, pins in c.REFS.items()}
    candidate = c.derive(refs)[0]
    pins = json.loads(refs["lumen-1"]["result.json"])["inputs"]
    require({k: sha(v) for k, v in assets.items()} == pins, "A/B assets")
    import launch5 as L
    L.environment()
    reader = template["reader"]
    files = {name: L.read_member(HERE, name, reader[field])
             for field, name in READER_FILES.items()}
    w = module("worker4", HERE / "worker4-drive.py", files["worker4-drive.py"])
    drive = module("drive_source", HERE / "drive_source.py", files["drive_source.py"])
    L.adapter_check(ROOT, w)
    importer = module("inventory", ROOT / "evidence/importer.py",
                      L.read_member(ROOT, "evidence/importer.py", w.PINS["evidence/importer"]))
    sources = drive.load_sources(files["Q3a-r2-drive-locators.json"], reader["locator_map_sha256"],
                                 template["request"]["completion_sha256"], importer.MEMBERS)
    require(set(sources) == {"80", "90"} and all(sources.values()), "both Drive sources")
    import numpy as np
    from numpy.lib.introspect import opt_func_info
    target = opt_func_info(func_name="^power$", signature="float64")["power"]["ddd"]["current"]
    wheel, = (TEMP / "q3a-wheels").glob("numpy-*.whl")
    runtime = dict(python=platform.python_version(), glibc=platform.libc_ver()[1],
                   numpy=np.__version__, power_dispatch=target,
                   numpy_wheel_sha256=sha(wheel.read_bytes()),
                   numpy_binary_sha256=sha(Path(np._core._multiarray_umath.__file__).read_bytes()),
                   launcher_sha256=sha(Path(__file__).read_bytes()),
                   launch_inputs_sha256=sha(bundle), adapter_manifest_sha256=sha(encode(w.PINS)),
                   ab_reference_sha256=sha(encode(c.REFS)))
    frozen = dict(template["runtime"], numpy_binary_sha256=NUMPY_PIN,
                  launcher_sha256=trigger["launcher"], launch_inputs_sha256=trigger["sha256"],
                  adapter_manifest_sha256=sha(encode(w.PINS)), ab_reference_sha256=sha(encode(c.REFS)))
    for k in ("python_binary_sha256", "node_binary_sha256"):
        del frozen[k]
    if runtime != frozen:
        fields = sorted(k for k in runtime.keys() | frozen.keys()
                        if k not in runtime or k not in frozen or runtime[k] != frozen[k])
        save("runtime-stop.json", encode(dict(
            schema="q3a-runtime-stop/1",
            differing_fields=fields,
            expected={k: frozen[k] for k in fields if k in frozen},
            observed={k: runtime[k] for k in fields if k in runtime},
        )))
    require(runtime == frozen, "reviewed runtime")
    runtime.update(python_binary_sha256=sha(Path(sys.executable).read_bytes()),
                   node_binary_sha256=sha(NODE.read_bytes()))
    dest = {n: str(TEMP / ("stage-" + n)) for n in sources}
    declaration = dict(schema="q3a-source/4", root=str(ROOT), pins=w.PINS, git=w.MERGE,
                       sources={n: str(TEMP / ("unused-" + n)) for n in sources},
                       destinations=dest, support=support, archive=pins["adapter_zip"],
                       worker=reader["worker_sha256"])
    args = {k: declaration[k] for k in ("sources", "destinations", "support", "archive", "worker")}
    args["source_pin"] = sha(encode(declaration))
    w.source_check(ROOT, **args)
    return template, runtime, frozen, args, sources, (refs, candidate, assets, original, index)


def child(pipe, ctx, request, runtime, source_pin):
    require("GITHUB_TOKEN" not in os.environ, "credential in reader")
    _, measured, _, args, sources, inputs = prepare()
    import launch5 as L
    import worker4
    require(measured == runtime and args["source_pin"] == source_pin, "child drift")

    def gate(obs):
        pipe.send_bytes(obs)
        msg = L.receive(pipe, 1500, 4096)
        db = L.journal(DB, readonly=True)
        try:
            state, stored, acc = db.execute("SELECT state,obs,acc FROM runs WHERE id=?",
                                           (ctx["launch"],)).fetchone()
        finally:
            db.close()
        require(state == "RELEASING" and stored == obs and acc and L.boot_id() == ctx["boot_id"]
                and msg == encode(dict(release=sha(obs), acceptance=sha(acc))), "release denied")

    obs, rows = worker4.review4(ROOT, *inputs, request, sha(encode(request)), ctx, gate,
                                **args, drive_sources=sources)
    pipe.send_bytes(L.final_frame(obs, ctx, rows))
    pipe.close()


def save(name, raw):
    with (OUT / name).open("xb") as f:
        f.write(raw)
        f.flush()
        os.fsync(f.fileno())


def verifier(template, runtime, pre):
    import launch5 as L
    field = "pre_go_cli_sha256" if pre else "approval_cli_sha256"
    reader = template["reader"]
    pins = dict(node=runtime["node_binary_sha256"], cli=reader[field],
                verifier=reader["approval_verifier_sha256"])
    return Verifier(NODE, HERE / READER_FILES[field], pins, KEY, L.read_pinned)


def decisions(box, identity, plan, template, runtime, pre):
    expected, owner = pre.expected_decisions(plan, identity, KEY)
    cursor = box.post(b"Q3A_PLAN_V1\n" + plan + b"\n" + encode(expected) + b"\n" + encode(owner))
    deadline = time.monotonic() + 1200
    owner_id = box.owner_id()
    with verifier(template, runtime, True) as verify:
        signed = box.wait(lambda x: verify(x.body, expected), cursor, deadline)
        go = box.wait(lambda x: x.author_id == owner_id and x.body == encode(owner), cursor, deadline)
        require(box.identity() == identity and time.monotonic() < deadline, "stale job")
        receipt = pre.check_pre_reservation(plan, identity, KEY, signed.body, go.body,
                                            go.author_id, owner_id, pre.bind_pre_go_verifier(verify))
        save("decisions.json", encode(dict(binding=receipt, owner=go.receipt(), finch=signed.receipt())))


def supervise(box, identity, ctx, request, runtime, args, template, scopes):
    import launch5 as L
    import held4
    pin = sha(encode(request))
    launch = ctx["launch"]
    spawn = mp.get_context("spawn")
    pipe, remote = spawn.Pipe()
    proc = spawn.Process(target=child, args=(remote, ctx, request, runtime, args["source_pin"]))
    db = L.journal(DB)
    L.reserve(db, launch)
    try:
        proc.start()
        spawn_pid = proc.pid
        remote.close()
        obs = L.receive(pipe, 600, L.LIMIT_OBS)
        held4.check_observation(obs, pin, ctx, proc.pid)
        L.transition(db, launch, "RESERVED", "OBSERVED", obs=obs)
        save("observation.json", obs)
        expected = expected_approval(identity, ctx, pin, obs)
        cursor = box.post(b"Q3A_OBSERVATION_V1\n" + encode(expected) + b"\n" + obs)

        def candidates():
            nonlocal cursor
            for item in box.comments(cursor):
                cursor = max(cursor, item.id)
                yield item.body

        with verifier(template, runtime, False) as verify:
            require(await_and_release(db=db, pipe=pipe, child=proc, ctx=ctx, identity=identity,
                                      request_pin=pin, observation=obs, candidates=candidates,
                                      verify=verify, boot_id=L.boot_id, encode=encode,
                                      deadline=time.monotonic() + 1200, poll=5), "no release")
        final = L.receive(pipe, 2100, L.LIMIT_FINAL)
        proc.join(20)
        require(proc.exitcode == 0 and L.boot_id() == ctx["boot_id"], "reader exit")
        save("process.json", encode(dict(plan=launch, spawn_pid=spawn_pid, exit_pid=proc.pid,
                                         exitcode=proc.exitcode, observation=sha(obs))))
        summary = L.verify_final(final, obs, ctx, request, pin)
        for row in json.loads(final)["rows"]:
            key = "%d/%d" % tuple(row["row"])
            ev = json.loads(row["evidence"])
            require(ev["source_pin"] == args["source_pin"], "source binding")
            if row["disposition"] != "BLOCKED":
                require(encode(row["scope"]) == encode(scopes[key]), "scope mismatch")
            if row["disposition"] == "HELD_CLEAN":
                require(json.loads(row["exact"])["scope"] == ev["scope"], "arithmetic scope")
        L.transition(db, launch, "RELEASING", "HELD", final=final)
        save("summary.json", encode(dict(plan=launch, rows=summary, result=template["result"])))
        box.post(b"Q3A_HELD_V1\n" + (OUT / "summary.json").read_bytes())
    finally:
        pipe.close()
        remote.close()
        if proc.is_alive():
            proc.kill()
            proc.join()
        with db:
            db.execute("UPDATE runs SET state='STOPPED' WHERE id=? AND state!='HELD'", (launch,))
        db.close()


def main():
    os.umask(0o077)
    box = Mailbox(os.environ.pop("GITHUB_TOKEN"))
    for name in tuple(os.environ):
        if name.startswith(("ACTIONS_", "INPUT_")) or "TOKEN" in name:
            os.environ.pop(name)
    identity = box.identity()
    OUT.mkdir()
    template, runtime, frozen, args, sources, inputs = prepare()
    import launch5 as L
    import worker4 as w
    import held4
    import held
    import candidate
    path = HERE / "pre-reservation.py"
    pre = module("pre", path, path.read_bytes())
    spec = template["request"]
    raw = (HERE / "q3a-r2-independent-scopes.json").read_bytes()
    scopes = pre.read_scope_evidence(raw, spec["scope_evidence_sha256"],
                                     spec["expected_scope_sha256"], spec["completion_sha256"])
    ids = {}
    for n, dest in args["destinations"].items():
        Path(dest).mkdir()
        ids[n] = w.directory_id(dest)
    request = dict(schema="q3a-read-request/4", attempt=secrets.token_hex(32),
                   rows=held4.ROWS, completions=held4.FRESH, directory_ids=ids)
    held4.check_request(request)
    wire = encode(request)
    base = build_plan(template, identity, KEY, wire, sha(wire), ids, runtime, frozen, raw, HERE)
    plan = encode(dict(json.loads(base), source_pin=args["source_pin"], request_wire=wire.decode(),
                       bootstrap=json.loads(TRIGGER.read_bytes()), r6=R6, original=ORIGINAL, index=INDEX))
    save("plan.json", plan)
    refs, _, assets, _, _ = inputs
    oracle = module("oracle", ROOT / "oracle.py", assets["oracle"])
    try:
        a, b, versions = held._observe(refs["wright-r5"]["rev5.txt"], assets,
                                      json.loads(refs["lumen-1"]["result.json"])["inputs"], oracle)
    except ValueError as exc:
        # Recover only the pinned gate's returned verdicts. Never run A or B twice.
        frame = exc.__traceback__
        while frame and frame.tb_frame.f_code is not held._observe.__code__:
            frame = frame.tb_next
        if frame and str(exc) in ("A", "B"):
            observed = frame.tb_frame.f_locals
            a = observed["a"]
            host = candidate.select(a["A4_report"], "cpu_model cpu_flags_sha256")
            verdicts = {k: a[k] for k in ("A1", "A2", "A3", "now")}
            b = observed.get("b", {})
            checks = {k: b[k] for k in ("B1", "B2", "B5") if k in b}
            save("gate-stop.json", encode(dict(plan=sha(plan), gate=str(exc), host=host,
                                                A=verdicts, B=checks, reserved=False)))
        raise
    try:
        L.ab_compare(candidate, refs, a, b, versions)
    except ValueError:
        actual, _ = candidate.split_identity(candidate.full_identity(a, b, versions))
        reference, _ = candidate.split_identity(json.loads(refs["lumen-1"]["result.json"])["reader_identity"])
        require(sha(encode(reference)) == candidate.PROFILE, "reference identity")
        changed = sorted(k for k in reference if encode(actual[k]) != encode(reference[k]))
        report = dict(schema="q3a-profile-stop/1", plan=sha(plan), changed=changed,
                      measured=actual, expected=reference, profile_sha256=sha(encode(actual)),
                      expected_profile=candidate.PROFILE, expected_ab=candidate.AB_REF,
                      measured_ab=sha(encode(candidate.ab_projection(a, b))),
                      reserved=False, admitted=False, scoring=False)
        save("profile-stop.json", encode(report))
        print("Preflight refused, differing profile fields", changed)
        raise
    require(candidate.instance(a)["boot_id"] == identity["boot"], "preflight boot")
    save("preflight.json", encode(dict(plan=sha(plan), A=a, B=b, versions=versions)))
    decisions(box, identity, plan, template, runtime, pre)
    require(L.boot_id() == identity["boot"], "changed boot")
    ctx = dict(launch=sha(plan), attempt=request["attempt"], boot_id=identity["boot"],
               launcher=runtime["launcher_sha256"], challenge=secrets.token_hex(32))
    supervise(box, identity, ctx, request, runtime, args, template, scopes)


if __name__ == "__main__":
    main()

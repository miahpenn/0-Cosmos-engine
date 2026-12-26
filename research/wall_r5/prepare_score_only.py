"""Prepare the exact sealed r5 prefix for a read-only scorer; no evolution."""
import argparse
import hashlib
import json
import pathlib
import re
import zipfile

ARCHIVE_SHA = "2247e602dda3e47478d742cf6388a2f377179caa5b3074367266d00bcab0e969"
ARCHIVE_SIZE = 3265070887
LATE = "results/Curved_n256_m16/001769.npz"
LOG = "Curved_n256_m16.stdout"
PROVIDER = json.loads("{\"A_n64_m8\":{\"missing\":[],\"last\":384,\"duplicate\":false,\"sha\":\"600a182cca745fbadbc9a019bb5d48726d76033d28c905e735a3b198458be98d\"},\"B_n64_m8\":{\"missing\":[],\"last\":384,\"duplicate\":false,\"sha\":\"cea7ed238b1cbf9c632124aa6e800cf9bfd1d19f51b52e80efe05b466846e0ea\"},\"Curved_n64_m8\":{\"missing\":[],\"last\":384,\"duplicate\":false,\"sha\":\"3e1e29502ad2afe81875cebdd0729a3d5a29afef2dd1be415dd9a07a382d55d4\"},\"A_n128_m8\":{\"missing\":[],\"last\":768,\"duplicate\":false,\"sha\":\"000b8270f26040d9326a4e2c1316586c5ec8c750ee737ae83f33d3b2b21b3cee\"},\"B_n128_m8\":{\"missing\":[241,245],\"last\":768,\"duplicate\":false,\"sha\":\"86dd187adf0416492e404af8553d9f01c2b067aa1f56571ac0c4e5bb0ce455ba\"},\"A_n256_m8\":{\"missing\":[329],\"last\":1536,\"duplicate\":false,\"sha\":\"0f216dca05f0f3e01de1d9a48a6be8c9d0d448448ffa43a0d9d2f42d13fd170f\"},\"Curved_n128_m8\":{\"missing\":[144],\"last\":768,\"duplicate\":false,\"sha\":\"c16decdd35bf93f90e6a6aaf924dcbb37caa61e8dc7659da9f992bfe091a1bcb\"},\"B_n256_m8\":{\"missing\":[1093],\"last\":1536,\"duplicate\":false,\"sha\":\"40261f2675e7d7bd6eae8adc07f824db24d6bd7117a7c99d9fd181281f09f913\"},\"A_n256_m16\":{\"missing\":[2203],\"last\":3072,\"duplicate\":false,\"sha\":\"f9de08bcc68939f921ad1f110c0b1a57759c6d93896733e642327abef94ca51f\"},\"Curved_n256_m8\":{\"missing\":[],\"last\":1536,\"duplicate\":false,\"sha\":\"cb677b2253e64b02aea5fe9fbadcd2fc9463fda613e5f6933f978af53ac68dc2\"},\"B_n256_m16\":{\"missing\":[],\"last\":3072,\"duplicate\":false,\"sha\":\"2b1906706ed370e87438743352ba2186a97ea1ea0332839862195c839b0f4b62\"},\"Curved_n256_m16\":{\"missing\":[],\"last\":1768,\"duplicate\":false,\"sha\":\"ec38fbe51176c2a00423c951aa2514b8a8284427679edec98341271a95b395f7\"}}")
def need(ok, message):
    if not ok:
        raise ValueError(message)
def digest_stream(f, output=None):
    h = hashlib.sha256()
    for chunk in iter(lambda: f.read(1024 * 1024), b""):
        h.update(chunk)
        if output is not None:
            output.write(chunk)
    return h.hexdigest()
def prepare(archive, out, evidence, verify_only=False):
    need(archive.stat().st_size == ARCHIVE_SIZE, "archive byte count")
    with archive.open("rb") as f:
        need(digest_stream(f) == ARCHIVE_SHA, "outer SHA")
    if not verify_only:
        out.mkdir()
    evidence.mkdir(exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        names = [e.filename for e in z.infolist() if not e.is_dir()]
        need(len(names) == len(set(names)), "duplicated ZIP member")
        manifest = z.read("evidence.sha256")
        entries = {}
        for line in manifest.decode("ascii").splitlines():
            m = re.fullmatch(r"([0-9a-f]{64})  \./(.+)", line)
            need(m is not None, "malformed manifest")
            dig, name = m.groups()
            p = pathlib.PurePosixPath(name)
            need(name not in entries and not p.is_absolute() and ".." not in p.parts and "\\" not in name, "manifest path")
            entries[name] = dig
        need(len(entries) == 16038, "manifest count")
        need(set(names) == set(entries) | {"evidence.sha256", LATE}, "archive membership")
        evidence.joinpath("original-evidence.sha256").write_bytes(manifest)
        if not verify_only:
            out.joinpath("evidence.sha256").write_bytes(manifest)
        lines_all = []
        seen = set()
        for name, dig in entries.items():
            dst = out / name
            if not verify_only:
                dst.parent.mkdir(parents=True, exist_ok=True)
            if name.endswith(".stdout") and name.removesuffix(".stdout") in PROVIDER:
                original = z.read(name)
                data = original
                if name == LOG:
                    i = original.rindex(b"FRONTIER Curved_n256_m16 1769 ")
                    data = original[:i]
                    tail = original[i:]
                    need(re.fullmatch(rb"FRONTIER Curved_n256_m16 1769 [0-9a-f]{64}\n", tail) is not None, "late stdout shape")
                    need(tail == b"FRONTIER Curved_n256_m16 1769 b6d47f7c12e4f3b8858df01429364ad2e46a358547fae1aedae3215c355c2e16\n", "late stdout identity")
                    evidence.joinpath("unsealed-1769.stdout-tail").write_bytes(tail)
                need(hashlib.sha256(data).hexdigest() == dig, "sealed stdout " + name)
                arm = name.removesuffix(".stdout")
                p = PROVIDER[arm]
                rows = re.findall(rb"^FRONTIER "+arm.encode()+rb" (\d+) ([0-9a-f]{64})$", data, re.M)
                need(len(rows) == p["last"] + 1 and [int(i) for i,h in rows] == list(range(p["last"]+1)), "frontier sequence " + arm)
                canon = [b"FRONTIER "+arm.encode()+b" "+i+b" "+h+b"\n" for i,h in rows]
                subset = b"".join(l for l,(i,h) in zip(canon,rows) if int(i) not in p["missing"])
                need(hashlib.sha256(subset).hexdigest() == p["sha"], "provider frontier mismatch " + arm)
                for i,h in rows:
                    member=f"results/{arm}/{int(i):06d}.npz"
                    need(entries.get(member) == h.decode(), "frontier not bound to seal " + member)
                if arm != "Curved_n256_m16":
                    need(data.endswith(b"NUMERICAL_END "+arm.encode()+b" "+rows[-1][1]+b"\n"), "missing terminal marker")
                else:
                    need(b"NUMERICAL_END" not in data, "interrupted arm falsely complete")
                lines_all.extend(canon)
                seen.add(arm)
                if not verify_only:
                    dst.write_bytes(data)
            else:
                with z.open(name) as f:
                    if verify_only:
                        got = digest_stream(f)
                    else:
                        with dst.open("xb") as g:
                            got = digest_stream(f,g)
                need(got == dig, "sealed hash " + name)
        need(seen == set(PROVIDER) and len(lines_all) == 15988, "frontier roster")
        need(sum(1 for name in entries if name.endswith(".npz")) == 15988, "sealed NPZ roster")
        evidence.joinpath("expected-frontiers.txt").write_bytes(b"".join(lines_all))
        evidence.joinpath("provider-frontier-digests.json").write_text(json.dumps(PROVIDER, indent=2)+"\n")
        evidence.joinpath("archive-verification.json").write_text(json.dumps({"archive_sha256":ARCHIVE_SHA,"sealed":len(entries),"frontiers":len(lines_all),"provider_clean":15982,"interleaved_covered_by_sealed_stdout":6,"excluded":LATE,"sealed_last":1768},indent=2)+"\n")
    print("SEALED 16038; FRONTIERS 15988; 15982 independently parsed provider rows; excluded late 1769", flush=True)
if __name__ == "__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("archive",type=pathlib.Path)
    cli.add_argument("out",type=pathlib.Path)
    cli.add_argument("evidence",type=pathlib.Path)
    cli.add_argument("--verify-only",action="store_true")
    a=cli.parse_args()
    prepare(a.archive,a.out,a.evidence,a.verify_only)

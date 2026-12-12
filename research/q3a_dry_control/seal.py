"""Q3a dry-control: one seal over the capture, stage checks, R and B_update (A2 C3 item 2).

Written once, before either C read. Both C reads and the verdict call verify().
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as cm  # noqa: E402

SEALED = (cm.CAPTURE_NPZ, cm.MANIFEST, cm.COMPLETION, cm.STAGE_CHECKS, cm.R_OUT, cm.B_OUT)


def write(outdir):
    for fn in (cm.C_INTACT, cm.C_OMIT):
        if os.path.exists(os.path.join(outdir, fn)):
            cm.fail("a C read exists before the seal")
    for fn in SEALED:
        if not os.path.exists(os.path.join(outdir, fn)):
            cm.fail("cannot seal: missing %s" % fn)
    cm.write_json(os.path.join(outdir, cm.SEAL), {
        "files_sha256": {fn: cm.sha256_file(os.path.join(outdir, fn)) for fn in SEALED},
        "source_sha256": cm.source_shas()})


def verify(outdir):
    p = os.path.join(outdir, cm.SEAL)
    if not os.path.exists(p):
        cm.fail("no seal; C reads need the sealed capture, R and B_update")
    s = cm.read_json(p)
    for fn, sha in s["files_sha256"].items():
        if cm.sha256_file(os.path.join(outdir, fn)) != sha:
            cm.fail("sealed file changed: %s" % fn)
    if cm.source_shas() != s["source_sha256"]:
        cm.fail("fixture source changed since the seal")
    s["seal_sha256"] = cm.sha256_file(p)
    return s


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    write(ap.parse_args().outdir)
    print("sealed")

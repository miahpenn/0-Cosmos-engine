#!/usr/bin/env python3
"""A0 capture seal-and-readback verifier (PROPOSED, r7 section 6.5 / r7 Amendment 1).

Standard library only. It never imports the capture or engine code.

Two commands:

  seal    Split one NPY v1 record (first axis = tick) into chunk files:
          chunk 0 = the NPY header, then chunks of at most --rows rows.
          Writes <name>.manifest.json next to the chunks and prints the
          manifest's sha256, which the approver records independently.

  verify  Re-read the chunks from a destination directory and check, against
          an independently recorded manifest sha256:
            - the manifest's own sha256;
            - the header: NPY magic, version 1.0, little-endian float64,
              C order, the declared shape, and the measured header length;
            - every chunk's length and sha256;
            - byte offsets contiguous from 0 and tick ranges contiguous,
              with no gap, duplicate or reordering;
            - the whole-file sha256 of the reassembled stream;
            - optionally, byte equality with an original file.
          Exit 0 = READBACK VERIFIED, 1 = FAILED, 2 = usage or input error.
          The result is printed as one JSON line (for a job log).

Nothing here judges the physics. It attests bytes, coverage and seals only.
"""
import argparse
import ast
import hashlib
import json
import os
import sys

MAGIC = b"\x93NUMPY"
SCHEMA = "a0-readback-manifest/1"
READ = 1 << 20


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(READ)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def parse_npy_header(raw):
    """Parse an NPY v1.0 header. Returns (header_len, descr, fortran, shape).

    header_len counts every byte before the payload (magic, version, length
    field, header text and padding)."""
    if len(raw) < 10 or raw[:6] != MAGIC:
        raise ValueError("not an NPY file (bad magic)")
    if raw[6:8] != b"\x01\x00":
        raise ValueError("NPY version %d.%d, only 1.0 is accepted" % (raw[6], raw[7]))
    hlen = int.from_bytes(raw[8:10], "little")
    total = 10 + hlen
    if len(raw) < total:
        raise ValueError("truncated NPY header")
    text = raw[10:total].decode("latin1")
    if not text.endswith("\n"):
        raise ValueError("NPY header does not end in newline")
    d = ast.literal_eval(text.strip())
    if not isinstance(d, dict) or set(d) != {"descr", "fortran_order", "shape"}:
        raise ValueError("unexpected NPY header keys")
    return total, d["descr"], d["fortran_order"], tuple(d["shape"])


def check_header(header_len, descr, fortran, shape, want_shape=None):
    if descr != "<f8":
        raise ValueError("dtype %r, expected '<f8'" % (descr,))
    if fortran is not False:
        raise ValueError("fortran_order must be False (C order)")
    if len(shape) < 1 or shape[0] < 1:
        raise ValueError("shape %r has no tick axis" % (shape,))
    if want_shape is not None and tuple(want_shape) != tuple(shape):
        raise ValueError("shape %r, declared %r" % (shape, tuple(want_shape)))
    if header_len % 64 != 0:
        raise ValueError("header length %d is not a multiple of 64" % header_len)


def row_bytes(shape):
    n = 8
    for s in shape[1:]:
        n *= s
    return n


def plan_chunks(shape, header_len, rows, tick_start):
    """Chunk 0 = header; then ceil(T/rows) row chunks, the last possibly short."""
    rb = row_bytes(shape)
    plan = [dict(index=0, kind="header", offset=0, length=header_len,
                 tick_start=None, tick_end=None)]
    t, off, k = 0, header_len, 1
    while t < shape[0]:
        n = min(rows, shape[0] - t)
        plan.append(dict(index=k, kind="rows", offset=off, length=n * rb,
                         tick_start=tick_start + t, tick_end=tick_start + t + n - 1))
        off += n * rb
        t += n
        k += 1
    return plan


def parse_shape(text):
    return tuple(int(x) for x in text.split(","))


def cmd_seal(a):
    src = a.record
    with open(src, "rb") as f:
        head = f.read(65536)
    header_len, descr, fortran, shape = parse_npy_header(head)
    check_header(header_len, descr, fortran, shape,
                 parse_shape(a.shape) if a.shape else None)
    size = os.path.getsize(src)
    expect = header_len + shape[0] * row_bytes(shape)
    if size != expect:
        raise ValueError("file is %d bytes, header+payload is %d" % (size, expect))
    name = a.name or os.path.splitext(os.path.basename(src))[0]
    os.makedirs(a.dest, exist_ok=True)
    plan = plan_chunks(shape, header_len, a.rows, a.tick_start)
    whole = hashlib.sha256()
    chunks = []
    with open(src, "rb") as f:
        for c in plan:
            f.seek(c["offset"])
            b = f.read(c["length"])
            if len(b) != c["length"]:
                raise ValueError("short read in chunk %d" % c["index"])
            whole.update(b)
            fn = "%s.chunk%04d.bin" % (name, c["index"])
            path = os.path.join(a.dest, fn)
            if os.path.exists(path):
                raise ValueError("refusing to overwrite %s" % path)
            with open(path, "xb") as g:
                g.write(b)
            chunks.append(dict(c, file=fn, sha256=sha256_bytes(b)))
    manifest = dict(schema=SCHEMA, name=name, source_bytes=size,
                    header_len=header_len, descr=descr, fortran_order=False,
                    shape=list(shape), row_bytes=row_bytes(shape),
                    rows_per_chunk=a.rows, tick_start=a.tick_start,
                    tick_end=a.tick_start + shape[0] - 1,
                    whole_sha256=whole.hexdigest(), chunks=chunks)
    mbytes = (json.dumps(manifest, indent=1, sort_keys=True) + "\n").encode()
    mpath = os.path.join(a.dest, name + ".manifest.json")
    with open(mpath, "xb") as g:
        g.write(mbytes)
    out = dict(command="seal", name=name, manifest=os.path.basename(mpath),
               manifest_sha256=sha256_bytes(mbytes), whole_sha256=manifest["whole_sha256"],
               header_len=header_len, shape=list(shape), chunks=len(chunks),
               tick_start=manifest["tick_start"], tick_end=manifest["tick_end"])
    print(json.dumps(out, sort_keys=True))
    return 0


def verify(dest, manifest_name, expect_manifest_sha, want_shape=None,
           want_tick_start=None, want_tick_end=None, original=None):
    """Return (ok, findings, summary). Never raises on a data problem."""
    bad = []
    mpath = os.path.join(dest, manifest_name)
    try:
        with open(mpath, "rb") as f:
            mbytes = f.read()
    except OSError as e:
        return False, ["manifest unreadable: %s" % e], {}
    msha = sha256_bytes(mbytes)
    if msha != expect_manifest_sha.lower():
        bad.append("manifest sha256 %s does not match the recorded %s" % (msha, expect_manifest_sha))
        return False, bad, dict(manifest_sha256=msha)
    m = json.loads(mbytes)
    if m.get("schema") != SCHEMA:
        bad.append("manifest schema %r" % m.get("schema"))
        return False, bad, {}
    shape = tuple(m["shape"])
    if want_shape is not None and shape != tuple(want_shape):
        bad.append("manifest shape %r, declared %r" % (shape, tuple(want_shape)))
    if want_tick_start is not None and m["tick_start"] != want_tick_start:
        bad.append("tick_start %r, declared %r" % (m["tick_start"], want_tick_start))
    if want_tick_end is not None and m["tick_end"] != want_tick_end:
        bad.append("tick_end %r, declared %r" % (m["tick_end"], want_tick_end))
    if m["tick_end"] - m["tick_start"] + 1 != shape[0]:
        bad.append("tick range does not match shape[0]")
    if m["row_bytes"] != row_bytes(shape):
        bad.append("row_bytes inconsistent with shape")
    # The manifest's own chunk plan must be the one its fields imply.
    plan = plan_chunks(shape, m["header_len"], m["rows_per_chunk"], m["tick_start"])
    chunks = m["chunks"]
    if len(chunks) != len(plan):
        bad.append("manifest lists %d chunks, layout implies %d" % (len(chunks), len(plan)))
    for c, p in zip(chunks, plan):
        for k in ("index", "kind", "offset", "length", "tick_start", "tick_end"):
            if c.get(k) != p[k]:
                bad.append("chunk %r field %s is %r, layout implies %r"
                           % (c.get("index"), k, c.get(k), p[k]))
    names = [c.get("file") for c in chunks]
    if len(set(names)) != len(names):
        bad.append("duplicate chunk file names")
    if bad:
        return False, bad, dict(manifest_sha256=msha)
    whole = hashlib.sha256()
    orig = open(original, "rb") if original else None
    try:
        for c in chunks:
            path = os.path.join(dest, c["file"])
            try:
                with open(path, "rb") as f:
                    b = f.read()
            except OSError as e:
                bad.append("chunk %d unreadable: %s" % (c["index"], e))
                continue
            if len(b) != c["length"]:
                bad.append("chunk %d is %d bytes, manifest says %d" % (c["index"], len(b), c["length"]))
            if sha256_bytes(b) != c["sha256"]:
                bad.append("chunk %d sha256 mismatch" % c["index"])
            if c["index"] == 0:
                try:
                    hl, descr, fortran, hshape = parse_npy_header(b)
                    check_header(hl, descr, fortran, hshape, shape)
                    if hl != m["header_len"] or hl != len(b):
                        bad.append("measured header length %d, manifest %d" % (hl, m["header_len"]))
                except ValueError as e:
                    bad.append("header: %s" % e)
            whole.update(b)
            if orig is not None and orig.read(len(b)) != b:
                bad.append("chunk %d differs from the original file" % c["index"])
        if orig is not None and orig.read(1):
            bad.append("original file is longer than the reassembled stream")
    finally:
        if orig is not None:
            orig.close()
    wsha = whole.hexdigest()
    if wsha != m["whole_sha256"]:
        bad.append("whole-file sha256 %s, manifest %s" % (wsha, m["whole_sha256"]))
    summary = dict(manifest_sha256=msha, whole_sha256=wsha, header_len=m["header_len"],
                   shape=list(shape), chunks=len(chunks), tick_start=m["tick_start"],
                   tick_end=m["tick_end"], bytes=sum(c["length"] for c in chunks))
    return not bad, bad, summary


def cmd_verify(a):
    ok, bad, summary = verify(a.dest, a.manifest, a.expect_manifest_sha256,
                              parse_shape(a.shape) if a.shape else None,
                              a.tick_start, a.tick_end, a.original)
    out = dict(command="verify", result="READBACK VERIFIED" if ok else "READBACK FAILED",
               findings=bad, **summary)
    print(json.dumps(out, sort_keys=True))
    return 0 if ok else 1


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("seal")
    s.add_argument("record")
    s.add_argument("--dest", required=True)
    s.add_argument("--tick-start", type=int, required=True)
    s.add_argument("--rows", type=int, default=64)
    s.add_argument("--shape", help="declared shape, e.g. 4003,4,2400")
    s.add_argument("--name")
    v = sub.add_parser("verify")
    v.add_argument("--dest", required=True)
    v.add_argument("--manifest", required=True)
    v.add_argument("--expect-manifest-sha256", required=True)
    v.add_argument("--shape")
    v.add_argument("--tick-start", type=int)
    v.add_argument("--tick-end", type=int)
    v.add_argument("--original")
    a = p.parse_args(argv)
    try:
        return cmd_seal(a) if a.cmd == "seal" else cmd_verify(a)
    except (ValueError, OSError) as e:
        print(json.dumps(dict(command=a.cmd, result="ERROR", error=str(e))))
        return 2


if __name__ == "__main__":
    sys.exit(main())

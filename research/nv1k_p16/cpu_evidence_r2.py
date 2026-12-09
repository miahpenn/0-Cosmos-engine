"""Offline CPU evidence classifier, P16 r2 proposal.

Only the two validated result strings may appear on stdout.
Read failure, malformed/absent records and ambiguous results are hard stops.
This code performs no privileged operations or numerical imports.
"""
import re
import sys
from pathlib import Path

REQUIRED = frozenset(("avx2", "avx512f", "avx512cd"))


def classify(text):
    if not text.strip():
        raise ValueError("empty CPU evidence")
    seen = set()
    missing = False
    for block in re.split(r"\n[ \t]*\n", text.strip()):
        fields = {}
        for line in block.splitlines():
            key, sep, val = line.partition(":")
            if not sep or not key.strip():
                raise ValueError("malformed CPU field")
            key, val = key.strip(), val.strip()
            if key in ("processor", "flags"):
                if key in fields:
                    raise ValueError("duplicate CPU field")
                fields[key] = val
        if set(fields) != {"processor", "flags"}:
            raise ValueError("incomplete processor record")
        pid = fields["processor"]
        if not re.fullmatch(r"(0|[1-9][0-9]*)", pid) or pid in seen:
            raise ValueError("invalid or duplicate processor number")
        seen.add(pid)
        flags = fields["flags"].split()
        if not flags or any(not re.fullmatch(r"[a-zA-Z0-9_]+", f) for f in flags):
            raise ValueError("invalid CPU flag evidence")
        missing |= not REQUIRED.issubset(flags)
    if not seen:
        raise ValueError("no processors")
    return "hardware_miss=true" if missing else "hardware_miss=false"


def collect(path):
    # Read must succeed before classification; never infer a miss from exit code.
    return classify(Path(path).read_text(encoding="ascii", errors="strict"))


def main(argv):
    if len(argv) != 1:
        raise ValueError("one evidence path required")
    result = collect(argv[0])
    if result not in ("hardware_miss=true", "hardware_miss=false"):
        raise ValueError("invalid classifier result")
    print(result, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])

#!/usr/bin/env bash
# Q3a dry-control: the whole fixture in its declared order. This RUNS physics steps
# (capture.py), so it needs --execute and his run go. Stops at the first failure.
# Usage: bash run_all.sh --execute OUTDIR   (OUTDIR must be new and outside this folder)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ "${1:-}" != "--execute" ] || [ -z "${2:-}" ]; then
  echo "usage: bash run_all.sh --execute OUTDIR (runs physics; needs a run go)" >&2; exit 2
fi
OUT="$(realpath -m "$2")"
case "$OUT/" in "$HERE"/*) echo "STOP: OUTDIR inside the fixture folder" >&2; exit 2;; esac
if [ -e "$OUT" ]; then echo "STOP: OUTDIR exists; one sealed capture only" >&2; exit 2; fi
mkdir -p "$OUT"
PY="python3 -I"
cd "$OUT"
$PY "$HERE/selftest_grad.py"
$PY "$HERE/capture.py" --execute --outdir "$OUT"        # one capture, 40 KDK steps
$PY "$HERE/stagecheck.py" --outdir "$OUT"
$PY "$HERE/reader_r.py" --outdir "$OUT"
$PY "$HERE/allowance.py" --outdir "$OUT"
$PY "$HERE/seal.py" --outdir "$OUT"
$PY "$HERE/reader_c.py" --outdir "$OUT"                  # intact read
$PY "$HERE/reader_c.py" --outdir "$OUT" --omit-fs-end    # the one reader change
$PY "$HERE/verdict.py" --outdir "$OUT"

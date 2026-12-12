#!/usr/bin/env bash
# Q3a dry-control: the whole fixture in its declared order, in one go on one machine (DECLARATION r1
# Amendment D-3: this thread's container; capture and replay must share it, well inside 10 minutes).
#   bash run_all.sh --preflight          zero steps: runtime gate, evo text check, algebra self-test
#   bash run_all.sh --execute OUTDIR     RUNS physics steps (needs his run go): preflight, one capture,
#                                        stage checks, R, B_update, seal, C intact, C omitted, verdict
# OUTDIR must be new and outside this folder. Stops at the first failure. capture.py repeats the runtime
# gate immediately before its first step.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="python3 -I"
T0=$(date +%s)
t() { echo "[q3a +$(( $(date +%s) - T0 ))s] $*"; }
preflight() {
  t "runtime gate (zero steps)"; $PY "$HERE/gate.py" > "$1/runtime_gate.json"
  python3 -I -c "import json,sys;g=json.load(open(sys.argv[1]));print('gate pass:',g['pass'],'| pow worst ulp',g['pow']['max_ulp_err'])" "$1/runtime_gate.json"
  t "evo text check (zero steps)"; $PY "$HERE/capture.py" --outdir "$1/no-capture"
  [ ! -e "$1/no-capture" ] || { echo "STOP: text check wrote output" >&2; exit 2; }
  t "algebra self-test (no force, no step)"; $PY "$HERE/selftest_grad.py"
}
case "${1:-}" in
  --preflight)
    P="$(mktemp -d)"; preflight "$P"; t "preflight passed; nothing stepped (records in $P)"; exit 0 ;;
  --execute)
    [ -n "${2:-}" ] || { echo "usage: bash run_all.sh --execute OUTDIR" >&2; exit 2; } ;;
  *) echo "usage: bash run_all.sh --preflight | --execute OUTDIR (runs physics; needs a run go)" >&2; exit 2 ;;
esac
OUT="$(realpath -m "$2")"
case "$OUT/" in "$HERE"/*) echo "STOP: OUTDIR inside the fixture folder" >&2; exit 2;; esac
if [ -e "$OUT" ]; then echo "STOP: OUTDIR exists; one sealed capture only" >&2; exit 2; fi
mkdir -p "$OUT/preflight"
cd "$OUT"
preflight "$OUT/preflight"
t "capture (one capture, 40 KDK steps)"; $PY "$HERE/capture.py" --execute --outdir "$OUT"
t "stage checks";            $PY "$HERE/stagecheck.py" --outdir "$OUT"
t "R";                       $PY "$HERE/reader_r.py" --outdir "$OUT"
t "B_update";                $PY "$HERE/allowance.py" --outdir "$OUT"
t "seal";                    $PY "$HERE/seal.py" --outdir "$OUT"
t "C intact";                $PY "$HERE/reader_c.py" --outdir "$OUT"
t "C with F_S,end dropped";  $PY "$HERE/reader_c.py" --outdir "$OUT" --omit-fs-end
t "verdict";                 $PY "$HERE/verdict.py" --outdir "$OUT"
( cd "$OUT" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
t "done"

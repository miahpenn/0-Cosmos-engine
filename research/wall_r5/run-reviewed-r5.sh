#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="$1"
test -d "$out"
test "$(cat "$out/cpu-verdict.txt")" = MATCH
cd "$here"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_ENABLE_X64=True JAX_PLATFORMS=cpu PYTHONDONTWRITEBYTECODE=1
export WALL_R5_QUALIFIED=yes
python -VV > "$out/python-version.txt"
python - <<'PY' > "$out/runtime.txt"
import sys,importlib.metadata as M
import numpy as np,jax
assert sys.version_info[:3]==(3,12,16)
for line in open('requirements-motion.txt'):
    name,v=line.strip().split('==');got=M.version(name);print(name,got);assert got==v
assert jax.config.read('jax_enable_x64') and jax.default_backend()=='cpu'
np.show_runtime();np.show_config()
PY
sha256sum -c SOURCE.sha256 > "$out/source-recheck.txt"
(cd dependencies/card5-archive; sha256sum -c pins6.sha256) > "$out/card5-input-pins.txt"
python -B controls_r5.py | tee "$out/inert-controls.stdout"
mkdir "$out/results"
# Three independent lanes on the SAME qualified worker, single thread per lane.
# Every pinned arm starts once, including if another independent arm refused.
run_group() {
  local arm=$1 n per name rc
  for spec in '64 8' '128 8' '256 8' '256 16'; do
    read -r n per <<< "$spec"; name="${arm}_n${n}_m${per}"
    printf 'NUMERICAL_BEGIN %s\n' "$name" | tee -a "$out/$arm-starts.txt"
    set +e
    python -Bu wall_r5.py --arm "$arm" --n "$n" --per "$per" --out "$out/results/$name" --enable-reviewed-motion 2> >(tee "$out/$name.stderr" >&2) | tee "$out/$name.stdout"
    rc=${PIPESTATUS[0]}
    set -e
    printf '%s %s\n' "$name" "$rc" | tee -a "$out/$arm-exits.txt"
  done
}
run_group A & ap=$!
run_group B & bp=$!
run_group Curved & cp=$!
wait "$ap"; wait "$bp"; wait "$cp"
cat "$out"/{A,B,Curved}-starts.txt > "$out/numerical-starts.txt"
cat "$out"/{A,B,Curved}-exits.txt > "$out/numerical-exits.txt"
test "$(wc -l < "$out/numerical-starts.txt")" = 12
test "$(sort -u "$out/numerical-starts.txt" | wc -l)" = 12
cat "$out"/*_n*_m*.stdout > "$out/expected-frontiers.log"
python -Bu score_r5.py "$out/results" --expected-frontiers "$out/expected-frontiers.log" | tee "$out/scorer.stdout"
test "$(awk '$2 != 0 {n++}; END {print n+0}' "$out/numerical-exits.txt")" = 0

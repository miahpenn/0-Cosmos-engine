# P4 standalone zero-step consumer
Corrected readback: 143/143 checks; a second generation was byte-identical. First run preserved under first/: both C and D covariant momentum exchange values had the wrong sign. Momentum is +V α Cφ ∂rφ into matter, whereas energy is −V α Cφ Π into matter. The scalar legs cancel them separately. No thresholds or fixtures changed.

The two equal-net face cases give exact signed directional energy fluxes ±27/128 and ±27/320. The duplicate exchange throws after valid face/exchange entries have been staged, and neither accepted ledger changes; a separate valid trial commits once. This is a manufactured consumer, not actual engine or caller evidence. No evolution, engine edits, production import, PR, or CI. Directional bins are the comparison model, not qualified transport. A later engine adapter needs a scoped review for real destination slots and nonzero spatial metric-gradient inputs.

Reproduce with Python 3 standard library from this folder:
  sha256sum -c RAW.SHA256SUMS
  sha256sum -c CODE.SHA256SUMS
  python -I -B consume.py . > new-readback.json
  cmp new-readback.json readback-v2.json
  python -I -B compare.py new-readback.json

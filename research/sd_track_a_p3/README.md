# P3 research boundary prototype: restart and held-domain stop

This is an unregistered prototype for default-off population wiring, based on
main e6b811c7dd99300b61e7c19d8ddaf01a90500524. It does not change
`engine/cosmos.py`, `engine/model_constants.py`, workflows, historical pins,
or legacy checkpoint bytes. No production caller uses this code.

## Contract implemented here

- `encode`/`decode` handle only the versioned active, transitions-off format.
  The record preserves held action and weight, all ordered cohort weights and
  comoving momenta, the seven background values, time and progress. It binds
  the active mode, family code/data digest, beta and a caller-provided
  cosmology-parameter digest. The installer must compute that digest from
  the actual configuration, not an arbitrary string. Wrong mode, model,
  duplicate keys, unsupported restored states and malformed fields reject.
  The existing legacy codec remains outside this prototype.
- `advance` takes a pure background RHS callback. The supplied held tuple is
  the pinned JOIN1 law; an empty held bin makes no table-domain request.
  The same ordered populations are carried at all stages, with no
  transition callback. Check the accepted start, trial midpoint, and trial
  endpoint. A coverage failure preserves the accepted immutable object.
  `stop_receipt` exposes the failed stage, both coordinates, the model
  binding, and the last accepted representation, or no accepted state on
  restore. Persisting records atomically is an integration responsibility.
- The prototype does not pick a physical clock, opt in an existing run,
  widen the table, infer release, or fall back to the lumped state.

```sh
python -B -m unittest research.sd_track_a_p3.test_contract -v
```

Eight synthetic controls check byte reproducibility after restore, ordered
cohorts and fixed action, bad model/mode data, unsupported restore,
midpoint/endpoint refusal, and the empty-held path. They are not a claim
of flag-off production byte parity or a production A3 regression.

## Still needed before protected implementation

Resolve the production call sites on the exact current main, then approve
the file list and blob pins. Candidate existing files on the stated base
are `engine/cosmos.py` (blob b3167ec972fa9b2511720ed87eb31bd77eda99ec)
and `engine/model_constants.py` (blob decb3395d2280e8f40be48ab5eb96693bc30cfd6).
The candidates are not an edit allowlist. Keep historical references pinned.
No production import of the research package. Required downstream controls
include flag-off byte parity, flag-on zero-held A3 at matched composition,
split-vs-lump/signed-source and transitions-off round-trip checks, and
actual caller restart/coverage integration. Production changes are separate.

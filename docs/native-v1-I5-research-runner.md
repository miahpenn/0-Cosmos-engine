# Native V1 I5: bounded research runner

I5 is an opt-in homogeneous research interface on the I4 tree merged in #617
(`3c94dd9`). The runner does not change I3, I4, the frozen guards,
production wiring, or scientific admission. Its integration in [PR #618](https://github.com/miahpenn/0-Cosmos-engine/pull/618)
added the exact runner path and blob to both historical Ricci tables.

## Entry points and recovery

- `run_fresh(accepted, reference_bytes, stop_tick=..., output_directory=...)`
  takes the caller's verified frozen tick-0 accepted state. A nonempty fresh
  segment attests the historical runtime before its first I3 call.
- `resume(checkpoint_path, receipt_path, reference_bytes, stop_tick=...,
  output_directory=...)` takes an explicitly selected, trusted pair. It checks
  the receipt's bound checkpoint filename in the same directory, passes the
  recorded digest to I4, and checks the restored tick against the receipt.
  It does not scan for, choose, or fall back to any other checkpoint.
- The explicit stop tick must be an integer, at most 8, no earlier than the
  input tick, and reachable at the input stride. If it equals the input tick,
  I5 returns the state and existing receipt without any I3 call or output
  directory creation. Resume still verifies the selected pair through I4.
- A nonempty segment uses a fresh, exclusively owned output directory under
  an existing parent. In each stride I3 advances once and writes its evidence.
  I4 publishes the accepted checkpoint. I5 then durably publishes a separate
  receipt with the tick, checkpoint filename relative to that receipt, and
  SHA-256 returned by I4. The receipt is written to a private staging file,
  synced, read back, linked at its final name without overwrite, and its
  directory is synced. Only then does I5 promote the returned state.
- On an I3, I4, or receipt failure, `SegmentStopped.committed` identifies
  the last committed state and receipt (no receipt at tick 0). No next stride
  starts and no attempt directory is erased. A checkpoint without its
  successfully published receipt is not a recovery point. If receipt directory
  sync fails after linking, I5 tries to unlink the tentative receipt and
  sync the cleanup. On a process crash or failed cleanup, a file's presence
  alone is not proof of a completed commit. Retain and select a known committed
  receipt; do not infer one from directory contents or recalculate a digest
  from an orphaned checkpoint.

The receipt format is deliberately not a signed run ledger or a guarantee
against colluding changes to a checkpoint and receipt. The caller selects and
trusts the receipt; I4 still owns provenance and content validation.

## Verification scope

Stubbed tests cover all four resolution/stride pairs, no-op and bounded
stops, explicit selection even when a newer receipt exists, missing and
mismatched pairs, and checkpoint-save/receipt-failure separation. They do not
evaluate the numerical engine.

## Phase I acceptance (P01)

Phase I's bounded homogeneous execution and restart objective is complete.
The four cases below are the E0 reference for Phase II. No repeat run is
needed to close this objective.

### Completed frozen restart matrix

All four authorized frozen homogeneous cases passed. Each case advanced from
tick 0 to tick 4, then resumed in a fresh, attested process on the same runner
using the explicitly selected tick-4 checkpoint and receipt. Each committed
receipt was checked against its checkpoint. Stage records, work ledgers, and
all 27 state/gauge blocks per committed tick matched byte for byte.

| Frozen case | Steps / receipts | Stage records | Work ledgers | State/gauge blocks |
| --- | ---: | ---: | ---: | ---: |
| N8, stride 1 | 8 | 24 | 8 | 216 |
| N8, stride 2 | 4 | 12 | 4 | 108 |
| N16, stride 1 | 8 | 24 | 8 | 216 |
| N16, stride 2 | 4 | 12 | 4 | 108 |
| **Total** | **24** | **72** | **24** | **648** |

At each earlier committed tick the oracle was the archived next-start
record. Each terminal tick-8 comparison used the final frozen endpoint's physical
state and `rate["outgoing_z"]`; the archive has no tick-8 start record.

N8 stride 2 was run on the pre-merge I5 candidate against `3c94dd9`.
The exercised runner is byte-identical to the merged runner, blob
`0297097118e31225a65cb1aae26267296390ae15`. The other three ran against
merged commit `b79f7c414174f40a2d187bb29ce11e9220de41fb`, tree
`b1c46b17fad839397c38feec3c627935dad96274`. PR #618
did not change I3, I4, the frozen native package, or the runtime preflight.

### Requirements and evidence

| Requirement | Evidence |
| --- | --- |
| Engine-owned native interface and guarded stage evaluation | [I1 contract](native-v1-I1-contract.md), [I2a adapter](native-v1-I2a-adapter.md), [I2b integration](https://github.com/miahpenn/0-Cosmos-engine/pull/614), and [I3 guarded step](https://github.com/miahpenn/0-Cosmos-engine/pull/616). Archived byte comparisons remain the numerical oracle. |
| Bounded execution and recovery from a selected pair | [I4 checkpoint](native-v1-I4-checkpoint.md), [I5 runner tests](../tests/test_native_v1_research_runner.py), and the fresh/resume records in each replay bundle. Stubbed rejection and receipt-publication tests support the failure behavior; the replays support the successful path. |
| Exact accepted state, stage, and work reproduction | Each bundle's `I5-verdict.json`, fresh/resume evidence, and `SHA256SUMS`. The final N8 stride-1 bundle also contains `I5-matrix-summary.json`. |
| Historical runtime attestation | `fresh/runtime-preflight.json` and `resume/runtime-preflight.json` in each bundle. All eight reported `profile-matched`: Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, NumPy AVX-512 F/CD, and both OpenBLAS libraries on single-threaded SkylakeX. |

Provenance pins:

- Frozen `V1_formal_research_results.zip` SHA-256: `252c5f3864f2ed9cd3db54affc84db4f485816c761f436e6a5e53fb24129cdaa`.
- Frozen reference bytes SHA-256: `ff57708dc1e6b10b577ea225dcc35d10824105f63119ab3db46afbd70a5c15d3`.
- Baseline vendor gitlink `vendor/bb-palatini-unified-r0`: `d6052d605673ce9d82cdc99b0df79855fa2ea215`.
- I5 runner SHA-256: `332e7d78b3363eaced10329ef19a204fddc0f2009551578dff50690e9e4f6b6e`.
- `native-v1-I5-candidate.patch` SHA-256 (N8 stride 2): `f072da82fa3ac9fbc585dff85fff6f240b2d4e77d54ff649acbbe8213630b0bb`.
- `native-v1-I5-integration.patch` SHA-256 ([PR #618](https://github.com/miahpenn/0-Cosmos-engine/pull/618)): `4060b8581973b705eda142a973723db7edcfe5ebc52ece88471d567a4da73f96`.

### Replay bundle index

Evidence ZIP SHA-256:

- N8 stride 1, `I5-N8-stride-1-restart-replay.zip`: `9ed3d90fdb8870518508275dd810b44a1682a8ed47571656ec66c1ec4c9f3cb0`.
- N8 stride 2, `I5-N8-stride-2-restart-replay.zip`: `45f3c147de83de29a270e4fffc8d8644b5cc7ae3c5e002efddfe66177e524535`.
- N16 stride 1, `I5-N16-stride-1-restart-replay.zip`: `fee46773ecf744e00f051219f8013bcb0fe94ce48f5b2f7a4ad7f0c0a6dfc2b5`.
- N16 stride 2, `I5-N16-stride-2-restart-replay.zip`: `c96135138b6bfb6aef9495732c8495932acf10613a09ab27a6025973ea8cc313`.

This closes the bounded four-case homogeneous restart check. It does not
establish cross-host restart compatibility, inhomogeneous boundary behavior,
long-horizon or coupled stability, portability of the arithmetic, or
scientific admission. Scientific admission remains false. No production
wiring or numerical safeguards changed.

# Native V1 I5: bounded research runner

I5 is an opt-in homogeneous research interface on the I4 tree merged in #617
(`3c94dd9`). It does not change I3, I4, the frozen guards, the Ricci tables,
production wiring, or scientific admission.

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

The first numerical gate, to be authorized separately, is only N8 stride 2
on the historical runtime: run `0 → 2 → 4`, then start a fresh process and
resume the explicit tick-4 checkpoint and receipt for `4 → 6 → 8`. Compare
all 12 stage records and four work ledgers byte for byte and the 27 accepted
blocks against archived starts at ticks 2, 4 and 6. There is no archived
tick-8 start: use the last archived endpoint's physical state and
`rate["outgoing_z"]` for the final comparison. No additional stride, other
case, tangent work, CI dispatch, or production change is included.

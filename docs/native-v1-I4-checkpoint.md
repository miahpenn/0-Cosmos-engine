# Native V1 I4: accepted-state checkpoint

This is an opt-in research interface on the I3 tree merged in #616 (`7d9d780`).
It does not edit the I3 step driver, numerical methods, frozen guards, Ricci
authorization tables, production defaults, or scientific admission.

## Save and resume

Call `save_checkpoint(successor, reference_bytes, step_directory, new_path)`
only with the actual state returned by `advance_one` and that call's completed,
unmodified evidence directory. The caller owns the directory and must not mix
evidence across calls or edit it concurrently. Save in the same process as I3.
Retain the returned SHA-256 separately in trusted run metadata. To restore, call
`load_checkpoint(path, reference_bytes, expected_sha256=retained_digest)`;
pass the returned state to I3 explicitly if another step has been authorized.
An initial state is not an I4 checkpoint. A final-tick checkpoint is readable
but the existing I3 schedule still refuses any subsequent step from it.

The versioned file holds resolution, stride, tick, the 27 ordered I1 binary64
blocks (little-endian; no numeric JSON round-trip), six original I3 stage and
binding records, and the exact work ledger. Evidence bytes have their own
hashes. The source, frozen reference, policy and runtime fingerprint are
recomputed on save and load. The historical runtime check records the Python
build, platform, CPU, NumPy dispatch, environment, and both BLAS configurations
and binaries. Installation paths are excluded from the comparison. The check
binds disk hashes and the measured runtime, not the identity of all objects
already in memory.

I4 checks record status, schedule, source/reference binding and record hashes,
the shared start/midpoint incoming gauge, the finite work ledger layout, and
bitwise identity between the checkpoint state and the endpoint's physical state
and **outgoing** gauge. I4 does not recalculate the ledger or authenticate a
fabricated I3 directory. I3's ledger does not carry its own run ID; its
association comes from the caller supplying the actual I3 output and the new
checkpoint binding its bytes. The expected digest must not be derived from a
file about to be loaded. Choosing the latest trusted digest is the caller's
responsibility. I4 is not a run loop, automatic restart, or cross-platform
numerical equivalence claim.

On a Linux filesystem supporting hard links and directory sync, I4 writes and
syncs a private staging file beside the destination, fully reads and validates
it, atomically links it at the new name without overwriting a prior checkpoint,
and syncs the parent directory before returning the digest. If directory sync
fails after publication, a complete file can be visible but no committed digest
is returned. Do not use that file as a restart point. After a failure, the
caller keeps the previously trusted checkpoint and continues with no fallback.

## Evidence for review

This candidate has stubbed tests only. The next separately authorized test is
an attested archived continuation in each of the four frozen N8/N16 × stride
1/2 cases. Run I3 once from the frozen tick-0 start to obtain the accepted
state and evidence, then save it. Load in a fresh process, run I3 exactly
once, and compare its three stage records, work ledger, and every successor
block against the frozen next stride and next start. Confirm each process
matches the required runtime before doing numerical work. The only
transitions are ticks 0 → 1 → 2, or 0 → 2 → 4 respectively. No additional
advances, tangent calculation, or admission change.

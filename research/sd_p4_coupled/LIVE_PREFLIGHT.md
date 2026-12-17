# P4 wall conditioning and legacy stepping preflight

The first live P4 check is one direct wall-lapse solve on the detached, authenticated #674 tick-1 endpoint through the #676 NPZ/companion reload. The production wall step and the historical #674 midpoint fixture retain their existing entry points. The legacy parity check uses the ordinary step in a separate pair of processes.

## Synthetic spatial preflight

Run this coupled-research entry point to record the existing retained spatial
readout for both shear signs of the manufactured R13 vacuum slice:

```sh
python -B -m research.sd_p4_coupled.spatial_preflight > spatial-preflight.json
```

The default 216-cell reference produces a paired HOLD. Supply `--cells 1080`
for the synthetic retained-total witness at that resolution. The paired receipt
includes both complete signed readouts and passes the retained total ceilings
only when both cases do. A refusal in either case emits no receipt. A completed
HOLD is a valid receipt. Qualification remains unscored and scientific
admission remains false at every resolution. The paired preflight uses the
uniform derivative and accesses only its manufactured inputs. The existing
saved-wall procedures and launch requirements below retain their own entry
points and evidence.

## Solver-free checks

From the checkout root, put the three pinned receipt ZIPs in the directory named by `P4_SAVED_WALL_EVIDENCE`. Use CPython 3.13.5, NumPy 2.3.5, SciPy 1.17.0, one BLAS thread and the pinned vendor commit. The explicit plugin records and stops any held entry during collection or testing.

```sh
export PYTHONPATH=.:research/sd_p4_coupled
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python -m pytest -q -p research.sd_p4_coupled.held_entry_guard \
  research/sd_p4_coupled/check_saved_wall_source.py \
  research/sd_p4_coupled/check_live_wall_preflight.py \
  tests/test_sd_p4_bound_wall_source.py \
  tests/test_tracefree_ricci_proper_radial.py::test_bound_wall_source_authorizes_only_the_reviewed_blob \
  tests/test_tracefree_ricci_proper_radial.py::test_p4_zero_step_authorizes_only_four_exact_paths \
  tests/test_tracefree_ricci_proper_radial.py::test_p4_wall_install_authorizes_only_the_reviewed_blob
```

The held-entry count must be zero. The stage controls substitute the saved lapse and K̇ for the direct solver, perturb a supported lapse word to invalidate the pre-write token, and run the real post-write source and row checks. The legacy controls exercise input authentication, detached restore, runtime refusal and receipt comparison. Both actual numerical results remain pending.

## One live conditioning check

Bind the clean candidate head, vendor `d6052d605673ce9d82cdc99b0df79855fa2ea215`, runtime fingerprint and exact input hashes to the first receipt. Supply the tick-1 `post-branch-sibling.npz` and companion from the #676 receipt plus the original `e0e43f05…` sealed checkpoint from #674. The future entry point is `live_wall_receipt.record(bundle, saved, expected_head=…, expected_runtime_sha256=…, enabled=True)`. It verifies the checkout, runtime and actual operator locations before permitting the direct solver's single dense call.

Require one direct solve on coefficients assembled from the guarded token. Install its lapse on the disposable state, mint again and compare raw charge, resolved and total stress, and Q byte for byte. Check positive lapse and K̇, native and assembled row caps, last-centre normalization, actual-face lapse and independent signed nodal legs. Record the carried and recomputed α, K̇ and actual-face lapse, their signed differences and byte equality, and any refusal. Report the native volume defect separately. The accepted input clock, prior ledger and checkpoint remain authoritative. A subsequent midpoint design must carry the accepted starting lapse, use `h/(2 α_R,start)` and `h/α_R,mid` on the trial stages, and mint after each change of slice.

## Legacy stepping parity

Use two fresh processes on one attested historical runtime, with the same bytes of [`legacy_step_parity.py`](legacy_step_parity.py) and vendor commit. The baseline is `7ba7e3a6a0ac60054230f9d2e9b7a4db7140be94`. The candidate is the final reviewed integration head. Copy the driver outside the checkout so that the baseline can import it with its own checkout at the front of `PYTHONPATH`. Both arms use the ordinary `V55ProductionKernel.step` signature and leave the P4 option omitted.

Use the 320-cell G4 `legacy-before.npz` from #676 with SHA-256 `95f948cfaf95abd388263e216bb4be8940f0a99d20796a5b136335d3cabed946` and fixed coordinate `dt = 2^-12`. The NPZ reconstructs a detached initial specimen with the ordinary metadata defaults, including an unset proper-volume reference. Scope the result to that specimen.

Use the read-only `_attest` preflight to capture and pin the runtime fingerprint. The historical profile uses `NPY_DISABLE_CPU_FEATURES=AVX512_SPR,AVX512_ICL,AVX512_CLX,AVX512_CNL,AVX512_SKX`, matching the repository's [Native V1 workflow](../../.github/workflows/native-v1-zero-step.yml). With that setting this workspace passed the profile probe and matched the G4 interpreter and both BLAS binary hashes. The local CPU model differs from the archived G4 worker. Qualify both parity arms on the same attested worker.

In each future arm, call `record` with the exact checkout head, runtime fingerprint and explicit opt-in, then write `encode_receipt(arm)` to a separate file. This verifies the pinned G4 checkpoint before the step and records array and non-NPZ state bytes, the accepted native checkpoint and the legacy stage sequence. Compare the two files with `decode_receipt` and `require_parity` at the approved candidate head. Require a real gauge solve and wall RHS in both traces and zero P4 calls.

The live stage and legacy parity receipts are separate evidence from the exact #678 source and Ricci permit review. Retain the draft until the applicable exact-head checks and launch preflight are resolved.

# A0 capture driver (PROPOSED, r7 Amendment 2). Build only: nothing here has run.

Built on Jeremiah's relayed "Draft and build" (22:06Z), after Finch's and Dot's reviews of r7.
Supersedes ../effective_capture_PROPOSED.py (3287bb41...).

| File | Role |
|---|---|
| build_capture.py | text substitution on ../effective.py (a8666c74), never runs it |
| effective_capture.py | the capture source; sha256 pinned in capture_driver.py |
| capture_driver.py | dryload (inert, both rulers), gate, capture (one ruler per command), stage |
| test_capture.py | 43 unit tests: build, recorder, seal wiring, gate, budget, dryload, stage, capture command (synthetic stand-in source) |
| contract_records.json | the three records' shapes, tick ranges and rows per chunk |

effective_capture.py differs from effective.py by exactly four lines:
1. `capture_setup(r,sig)` after the sponge line: the actual runtime grid and sigma.
2. `capture_boundary(i,s,d,ps,pd,a,b)` before the observer: state and cached forces at boundary i.
3. `if i==n: break` before the F2 line: stop straight after the last boundary; exactly n steps.
4. `capture_drift(i,ps,pd)` after both first half-kicks and before either drift: actual drift velocities.

With T = 350.025, n = 14001: boundaries 0..14001, steps 0..14000, no step 14002.
Records: trajectory [4003,4,2400] ticks 9999..14001; q3_cache [4001,2,802] boundaries 10000..14000;
q3_drift [4000,2,802] steps 10000..13999; r.npy and sig.npy (actual runtime arrays).
The hooks copy into preallocated NPY v1 files and never assign to the live arrays. A missing,
duplicate or out-of-order boundary or step, or an extra step, stops the capture.
After the evolution each record is sealed and read back with ../readback_verify.py.

## Pre-freeze fixes (Finch and Dot on 2e2e22cb; Jeremiah's relayed "Build the fixes", 22:19Z)

All values below are PROPOSED. None changes a predeclared gate.

1. **Pin digest.** `dryload` writes runtime_pin.json and prints its sha256, which Jeremiah records.
   `gate` and `capture` take that digest on its own (`--expect-pin-sha256`), read the pin once and
   stop before step 0 if the bytes differ. The gate reports three verdicts separately:
   runtime equal (CPU model, flags digest, cores, glibc, Python, NumPy, NumPy SIMD dispatch and
   BLAS line, ghost-constant hex), same container (boot id, host name, a local token written by
   the dry load), and same code (driver, verifier, capture source, contract, Q3a gate and spec).
   Plus the Q3a numeric checks and single threading. Any failure: exit 2, no physics step, and no
   automatic move to another host.
2. **Whole-command budget.** One timer of 570 s starts when the command starts and covers pin,
   gate, hashing, evolution, seal, readback and sums. An overrun writes INCOMPLETE.json, writes
   no completion manifest, exits 3, and uses up that ruler's attempt (attempts/onsetNN.json next
   to the pin): no retry under the same dry load. A ruler folder without
   completion_manifest.json is INCOMPLETE.
3. **Dry load.** Inert. Stages both rulers in one command: records are built in a local scratch
   folder (memory-mapped, outside /mnt/project-files), sealed into chunks written straight to
   `--out`, which must be /mnt/project-files/a0-capture-r7/dryload-<label>, and read back from there against the local
   original. Each of `--out` and `--scratch` needs 3 GB free (two rulers are 0.82 GB of records).
   It writes dryload_receipt.json with the pin digest, each ruler's completion digest, bytes
   and seal and readback times. The capture source bytes are read once, hashed and compiled.
4. **Drive route.** Each ruler folder ends with completion_manifest.json, listing every file with
   its size and sha256 and each record's manifest. `stage` copies one ruler folder to a local
   upload folder (Drive uploads can't read /mnt/project-files paths), re-hashes every copy, runs
   `verify-bundle` on it and writes an upload plan beside it. It uploads nothing. Duet's check:
   `python3 readback_verify.py verify-bundle --dir <download> --expect-completion-sha256 <recorded
   digest> --contract capture/contract_records.json`.
5. **Verifier.** `verify` now requires the contract's shape, tick range and rows per chunk, and
   fails a manifest that disagrees with them. contract_records.json holds the three records'
   shapes and ranges and is hash-pinned in the driver, which stops if its own constants differ.

## Finch's fixes on 877518c4 (Jeremiah's "Yes", 22:34Z)

1. **Failed gate stops the dry load.** If any gate verdict fails, `dryload` writes INCOMPLETE.json
   at `--out`, prints STOP and exits 2. It stages no ruler and writes no receipt. A rebuilt or
   recycled container fails the same-container verdict and stops; nothing ever repins itself.
2. **Timer armed through publication.** In `capture` and `dryload` the 570 s timer stays armed
   until the completion manifest is moved into place (and, for the dry load, until
   dryload_receipt.json is). Any failure after that point renames a published manifest to
   completion_manifest.REJECTED.json (and the receipt to dryload_receipt.REJECTED.json), writes
   INCOMPLETE.json and exits 3, so no accepted receipt remains. Unit tests cover a failed gate, a
   synthetic delay inside the final hashing and publication (dry load and capture), an overrun
   right after publication (dry load and capture), and the success cases. They use a synthetic
   stand-in source and a small contract; nothing here has timed the real evolution.
3. **Named destinations.**
   - Persistent: `/mnt/project-files/a0-capture-r7/dryload-<commit>` and
     `/mnt/project-files/a0-capture-r7/capture-<commit>`; the driver refuses any other `--out`.
   - Local scratch: `/home/user/a0-scratch/<same name>` (outside /mnt/project-files).
   - Local upload copy (`stage --to`): `/home/user/a0-upload/<same name>/onsetNN`.
   - Drive (PROPOSED, not created): folder "A0 capture r7 2026-12-12" in the archive root, with
     sub-folders mirroring the persistent ones (`capture-<commit>/onsetNN/...`).
4. **Duet's verifier pinned outside the bundle.** Duet takes readback_verify.py and
   capture/contract_records.json from git at the named commit, checks their sha256 against the
   values recorded in the declaration note, and only then runs `verify-bundle` on the Drive
   download against the completion digest recorded at capture time. Nothing in the bundle is
   used to verify the bundle. A local `stage` pass alone is not sign-off: sign-off needs Duet's
   Drive download check. Persistent originals stay until both readbacks pass.

Fallback host: the 9V74 on GitHub Actions (Jeremiah's decision, relayed by Lumen). The HP is out.
Nothing moves to another host automatically; a switch needs its own go.

Run order, each on its own go: `dryload`, then `capture --onset 90`, then `capture --onset 80`, each
one foreground command with OMP/OPENBLAS/MKL_NUM_THREADS=1, then `stage` and upload per ruler.

Note: reading back from /mnt/project-files may be served from that mount's local cache, so it
does not prove the remote copy. Duet's download check is the independent readback.

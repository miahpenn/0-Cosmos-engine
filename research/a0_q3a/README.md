# Q3a offline diagnostic adapter

Source archive SHA-256 `67efab51d5920b8c97207329dd017af2b762be656cf453b6e45fe79f9e8006c0`.
The implementation and fixture generator preserve the reviewed r2 bytes. The test module is named checks_joined.py for explicit full-size execution. It loads the private receipt pair only when supplied and adds a face-only digest mutation check.

From this directory, verify the Python files with `sha256sum -c SHA256SUMS` and run `python -B -m unittest -v checks_joined` with NumPy 2.3.5. Allow several GB of memory for full-size synthetic arrays. Five tests use synthetic inputs. For the sixth, set Q3A_RECEIPTS to a directory outside the checkout containing the exact RECEIPT-duet-readback-r2.md and duet.json. Their expected digests are in receipt.py. Missing or altered files in a supplied directory fail the test.

The entry point joined.candidate takes an explicit dictionary of all 200 immutable member byte strings, the completion bytes, original receipt and index bytes, onset and face. The caller must reject duplicate paths before building the dictionary. Exceptions block output. The original full-width force and stage checks precede projection. C, R and the 4000 update bounds share the same 4001 stored boundaries. The synthetic handoff instruments the three readers. The two-step reset control exercises the actual bound kernel at both faces.

Keep the scope, audit and trace together. The scoped digest binds the trace to its inputs. It does not cover C and R. Capture-runtime equivalence and a joint seal of C, R, B_update and runtime evidence remain open. All output stays INDETERMINATE with admission false. This code has no capture discovery, dispatch or scoring entry point.

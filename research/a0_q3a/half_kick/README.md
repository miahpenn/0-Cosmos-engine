# Q3a opt-in scalar controls

Run explicitly from this directory with standard-library Python and assertions
enabled. No files are imported by the parent adapter.

    sha256sum -c SHA256SUMS
    python -B -m unittest -v checks_cutoff checks_words checks_behavior

These seven tests cover ties, signed zero, subnormal inputs and results, and
the represented half-kick coefficient. With u = 2**-1074, the products at 39u
and 40u round to 0 and u. The outgoing kick at 40u is 2u. The word checker
compares both fields across all 802 cells at faces 300 and 800.

## Provenance

- Q3a-stage-cutoff-r2.zip SHA-256
  5be68b6010d5cccdd876118a899270d2cddf07e4303506c2eb75744da6e6b80f
- Q3a-half-kick-preflight.zip SHA-256
  9b8b6e043ffb2ee1ac987660b27a63518f740c83473f10d5734c9892ab4ce4c4

words.py and the renamed checks_words.py retain their original bytes.
checks_cutoff.py retains the zero-state and threshold tests with H constructed
directly from binary64 0.025. It omits grouped-reader dependencies.
checks_behavior.py retains the scalar suite and omits the NumPy array probe.
The parent oracle SHA-256 matches the cutoff archive at integration:
44e1b4b102ccf752cce24be5348d988c1eeacff15bba8e06c8b047010f8863a4.

No array probe, capture read, runtime attestation, stage scan or admission.
Passing scalar controls does not establish capture-runtime equivalence.

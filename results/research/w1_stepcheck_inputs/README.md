# Inputs of the W1 G4 stepping check (DESIGN r2 with AMENDMENT 1)

Committed by Wright on 2026-12-07 on Jeremiah's build go. All five files are records of W1 run 47697577145,
attempt 1 (AMD EPYC 9V74, harness ad4cb05 at P 9425d7f), as uploaded to Drive from the run's artifact. The
artifact itself (16015476168) could not be downloaded here, so the sha256 values below are the Drive copies'.

| File | Drive | sha256 | Use |
|---|---|---|---|
| B2n-full-t0.8235.npz | 1A0LrxYga-9usCsj6NmjDP4rumTpSPRYN | b6aa90ce...1b616 | dry-load saved state (loader with round trip) |
| B2n-full.json | 1R5pN745jsQAZocy1FsiRCtkTsk6oqgPy | 40fe7843...b44e | control (bit for bit) and stored S, S_late |
| B1n-full.json | 1egInD7fIJrXMsDRynXM8HQRSjLyRMj-9 | cdda63f0...1c50 | stored S, S_late, B1 as-coded drift |
| B1o-full.json | 1usEHCWH32tUWgttFfFz5YXhshePBSjlC | 6829582b...8100 | drift baseline, B1 |
| B2o-full.json | 11jLnH6qo-WtpMdZ6PM6af2O4J2gSTRZq | dd5aeba3...8176 | drift baseline, B2 |

Full sha256 values: SHA256SUMS. The stored as-coded readings from these files (score.py): S = -2.031e-13,
S_late = -1.217e-13, drift B1 +3.08e-10, B2 +6.08e-10, matching DESIGN r2 s5.

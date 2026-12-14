# Held X2 transfer

[Build design, Amendments 1–5](https://docs.google.com/document/d/1YkqnSFX5LU9Aga2h7t8AcxU-vHxd-82e7JefrQSrGNo/edit)

Pinned engine 6ea3ea990c851671cadc4fbd48717ca05d394af7. Research only. No default integration or scientific admission. For packaging checks require exact source digests, valid Python syntax, a complete local manifest and a research-only Git diff. No new numerical runs. Future runs require predeclared inputs and bands.

Archive SHA256 56efc2234f5c1a99cce57170871f9d59fef79008e1dc70eea9cc40435a9514d9. See X2-predeclaration.txt and X2-review.md. Run in a disposable copy from this directory with the pinned LF checkout. Use one BLAS thread. Preserve committed receipts.

    python -B build.py
    python -B law.py
    python -B evolve.py ../../engine
    python -B readback.py

Lumen reports identical knots and agreement to rounding across all four grids on Linux. The roughly 29-fold medium work contrast depends on the clock. At u=1 the flat held family's source per energy is about 1.5% weaker than the sea prescription. The 3.07e-6 Pi contrast depends on the run. The 5.6% grid gap is total-D sensitivity, not an error bound on the isolated harmonic. No X6 or X7 conversion. The archive/ scripts are historical inputs with original paths. The main four commands use package-local data. Use the portable sd_field_layer versions for standalone family work.

# P4 frozen one-face Euler check

Read-only fixture using the actual P4 face path (`_prepare`) from main
`07f974fa9301cfa97046b07f90c5557a8d74ff5f`. Two active interior cells and inert
padding; no centre, boundary, forces, coupling, engine stepping, or default changes.

Run from an isolated directory: `PYTHONPATH=/path/to/checkout OPENBLAS_NUM_THREADS=1 python one_face_euler.py`.
The independent Fraction targets are in the script. A binary64 result passes within
8 ulps of each rounded target; the staged signed ledger closes exactly.

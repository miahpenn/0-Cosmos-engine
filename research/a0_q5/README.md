# Q5 U2 whole-mask reader

Reviewed r2 ZIP SHA-256 `60149b7da3ad876e17bc368a46075e0a5ec88c1902cff423d870465701c5f2f4`. The four code and test files preserve the archive bytes.

Run `python -B -m unittest research.a0_q5.test_masks research.a0_q5.test_reader_row` from the repository root.

Call reader_row.report separately for each independently bound face, band and ruler. Reject duplicate keys before dictionary construction. None means the entire map is missing. Omit unavailable masks. Present masks require both complete energy pairs. Invalid data raises even with missing masks.

Supply certified whole-mask energies including any cross terms. The synthetic Gram example checks the decision logic only. Real source, basis and energy enclosures and host integration remain open.

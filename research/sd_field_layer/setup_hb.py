"""Recreate the T-B R=200 seed from the shipped dressed start. No evolution."""
from hashlib import sha256
from pathlib import Path
import numpy as np
import hbu

def main():
    here = Path(__file__).resolve().parent
    start = here / "dressedstart_w18995_dr005.npz"
    if sha256(start.read_bytes()).hexdigest() != "f3675f7111507a530b78694979d5c37f6ef57cfb7dfaec46270cab6d9a43cf95":
        raise ValueError("dressed seed mismatch")
    hbu.set_u(1.0)
    hb = hbu.HB(1.8995, (1, 3), (0, 2, 4), dr=0.05, R=200.0)
    with np.load(start, allow_pickle=False) as z:
        guess = hb.init_from(z["r"], z["t0_s"], z["t0_d"])
    x, gamma, ok, iterations = hb.solve(guess, tol=1e-10, maxit=50)
    residual = np.max(np.abs(hb.residual(x, gamma)))
    if not ok or not np.isfinite(residual) or residual >= 1e-10 or x[0] < 0.5:
        raise ValueError("held solution failed residual or amplitude check")
    with (here / "hb200.npz").open("xb") as output:
        np.savez(output, x=x, gamma=gamma, residual=residual, iterations=iterations)
    print("HB residual", residual)

if __name__ == "__main__":
    main()

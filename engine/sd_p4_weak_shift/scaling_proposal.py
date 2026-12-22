"""Review only. Scale the complete system supplied by the caller. No input files or entry point."""
import numpy as np

def scaled_candidate(K,rhs):
    if (rhs.ndim!=1 or K.shape!=(rhs.size,rhs.size) or not np.isfinite(K).all()
            or not np.isfinite(rhs).all() or np.any(K.diagonal()<=0)):
        raise ValueError("invalid original system")
    with np.errstate(over="raise",divide="raise",invalid="raise"):
        d=np.sqrt(K.diagonal())
        # No symmetrization, diagonal shift, cutoff, or RHS repair.
        H=(K/d[:,None])/d[None,:]
        y=np.linalg.solve(H,rhs/d)
        b=y/d
        residual=K@b-rhs
        if not np.isfinite(b).all() or not np.isfinite(residual).all():
            raise FloatingPointError("invalid original-unit result")
        return b,residual

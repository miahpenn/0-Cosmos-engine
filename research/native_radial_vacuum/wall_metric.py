"""Research-only physical metric derivatives on a bound native wall."""
import numpy as np

def wall_rows(grid, state, dA, dR, d2R):
    from engine.lattice_wall import LatticeNativeWallGrid
    if not isinstance(grid, LatticeNativeWallGrid):
        return
    fields = grid.tensor_fields
    if fields is None or any(getattr(fields,k) is not getattr(state,k)
                             for k in ('a','b','Aa','Lambda')):
        raise ValueError('wall requires live tensor binding')
    r = grid.centers
    h = grid.dr
    rg = grid.r_max + h*np.array([.5,1.5])
    def extend(u, power):
        shell = r**3*(1-u**power)
        z = 1-grid._wall_ghosts(shell,2)/rg**3
        if not np.all(z>0):
            raise ValueError('invalid wall metric')
        return np.r_[u[-4:],z**(1/power)]
    a = extend(state.a,-.75)
    b = extend(state.b,1.5)
    X = np.r_[state.X[-4:],grid._wall_ghosts(state.X,2)]
    if not np.all(X>0):
        raise ValueError('invalid wall X')
    R = np.r_[r[-4:],rg]*np.sqrt(b)/X
    def first(f):
        return (f[:-4]-8*f[1:-3]+8*f[3:-1]-f[4:])/(12*h)
    dA[-2:] = first(a/X**2)
    dR[-2:] = first(R)
    d2R[-2:] = (-R[:-4]+16*R[1:-3]-30*R[2:-2]+16*R[3:-1]-R[4:])/(12*h*h)

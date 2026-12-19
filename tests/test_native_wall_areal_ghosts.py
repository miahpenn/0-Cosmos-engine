from types import SimpleNamespace

import numpy as np

from engine.lattice_wall import LatticeNativeWallGrid, bind
from engine.native_geometry import NativeSphericalCellGrid, metric_connection_lambda
from engine.native_geometry.constraints import native_bssn_constraints
from engine.native_geometry.geometry import (
    _wall_radial_metric_outer_jets,
    native_bssn_geometry_terms,
)


def _state(n):
    g = LatticeNativeWallGrid(n, 12., clock="i-w1-face")
    one = np.ones(n)
    zero = np.zeros(n)
    s = SimpleNamespace(a=one.copy(), b=one.copy(), X=one.copy(),
                        alpha=one.copy(), Lambda=zero.copy(),
                        Aa=zero.copy(), K=zero.copy())
    return g, s


def test_flat_wall_roundoff():
    errors=[]
    for n in (24,48,96):
        g,s=_state(n)
        ng=bind(g,s)
        jets=_wall_radial_metric_outer_jets(ng,s.a,s.b,s.X)
        np.testing.assert_allclose(jets[0],0.,atol=2e-14,rtol=0)
        np.testing.assert_allclose(jets[1],1.,atol=2e-14,rtol=0)
        np.testing.assert_allclose(jets[2],0.,atol=2e-13,rtol=0)
        out=native_bssn_constraints(ng,s)
        assert max(abs(out['H'][-2:]))<3e-13
        errors.append(max(abs(out['H'][-2:])))
    return errors


def test_curved_fourth_order_wall_rows():
    errors=[]
    for n in (24,48,96):
        g,s=_state(n)
        r=g.centers; w=np.pi/12.; phase=w*r
        s.X[:]=1.+.01*np.cos(phase)**2
        ng=bind(g,s)
        x1=-.01*w*np.sin(2.*phase)
        x2=-.02*w*w*np.cos(2.*phase)
        exact=4.*s.X*(x2+2.*x1/r)-6.*x1*x1
        R=native_bssn_geometry_terms(ng,s)['R_metric']
        errors.append(max(abs(R[-2:]-exact[-2:])))
    assert all(12.<a/b<21. for a,b in zip(errors,errors[1:]))
    return errors


def test_nonconformal_wall_radial_metric_and_m_share_primary_ghosts():
    errors=[]
    generic=[]
    for n in (24,48,96):
        g,s=_state(n); r=g.centers; x=r/12.; ep=.035
        u=ep*(x*x-5.*x**4/7.)
        u1=ep*(2.*x-20.*x**3/7.)/12.
        u2=ep*(2.-60.*x*x/7.)/(12.**2)
        Y=1.-u
        s.a[:]=Y**(-4./3.); s.b[:]=Y**(2./3.)
        s.X[:]=1.+.01*np.cos(np.pi*x)**2
        x1=-.01*np.pi/12.*np.sin(2.*np.pi*x)
        x2=-.02*(np.pi/12.)**2*np.cos(2.*np.pi*x)
        # This primary pair satisfies the W1b condition at the wall.
        # The derived metric A does not have zero wall slope.
        A=s.a/s.X**2
        a1=A*(4.*u1/(3.*Y)-2.*x1/s.X)
        S=Y**(1./3.)/s.X
        sd=-u1/(3.*Y)-x1/s.X
        sdd=-(u2/Y+u1*u1/Y**2)/3.-x2/s.X+(x1/s.X)**2
        R=r*S;R1=S+r*S*sd;R2=2.*S*sd+r*S*(sdd+sd*sd)
        s.Aa[:]=.02*u/s.b**1.5
        ng=bind(g,s)
        s.Lambda[:]=metric_connection_lambda(ng,s)
        da,dR,d2R=_wall_radial_metric_outer_jets(ng,s.a,s.b,s.X)
        errors.append(max(abs(da-a1[-2:])))
        generic.append(max(abs(ng.cell_derivative_fourth(A,parity=1)[-2:]-a1[-2:])))
        assert errors[-1] < generic[-1]*.01
        expected_m=ng.cell_derivative_fourth(s.Aa,parity=1)[-2:]+3.*s.Aa[-2:]*dR/R[-2:]
        np.testing.assert_allclose(native_bssn_constraints(ng,s)['M_geometry'][-2:], expected_m,rtol=2e-14,atol=1e-19)
        rr=(R2-.5*a1*R1/A)/A
        expected_R=-4.*rr/R+2.*(1.-R1*R1/A)/R**2
        computed=native_bssn_geometry_terms(ng,s)['R_metric'][-2:]
        assert max(abs(computed-expected_R[-2:]))<3e-5
        assert max(abs(d2R-R2[-2:]))<3e-4
    assert all(11.<a/b<23. for a,b in zip(errors,errors[1:]))
    return errors,generic


def test_open_grid_has_no_wall_override():
    _,s=_state(24)
    g=NativeSphericalCellGrid(24,12.)
    assert _wall_radial_metric_outer_jets(g,s.a,s.b,s.X) is None
    out=native_bssn_constraints(g,s)
    assert all(np.isfinite(v).all() for v in out.values())



def _moving_profile(r, t):
    x=r/12.; w=np.pi/12.
    epsilon=.026+.004*t
    eta=.008-.001*t
    u=epsilon*(x*x-5.*x**4/7.)
    u1=epsilon*(2.*x-20.*x**3/7.)/12.
    u2=epsilon*(2.-60.*x*x/7.)/(12.**2)
    Y=1.-u
    a,b=Y**(-4./3.),Y**(2./3.)
    X=1.+eta*(1.+np.cos(w*r))
    x1=-eta*w*np.sin(w*r)
    x2=-eta*w*w*np.cos(w*r)
    A=a/X**2
    A1=A*(4.*u1/(3.*Y)-2.*x1/X)
    S=Y**(1./3.)/X
    Slog1=-u1/(3.*Y)-x1/X
    Slog2=-(u2/Y+u1*u1/Y**2)/3.-x2/X+(x1/X)**2
    R=r*S;R1=S+r*S*Slog1;R2=2.*S*Slog1+r*S*(Slog2+Slog1*Slog1)
    lam=.012+.003*t
    Aa=lam*u/(1.-u)
    Aa1=lam*u1/(1.-u)**2
    K=np.full_like(a,.03+.011*t)
    scalar=2.*(1.-R1*R1/A)/R**2-4.*(R2-.5*A1/A*R1)/(A*R)
    return (a,b,X,Aa,K,R,A,scalar-1.5*Aa**2+(2./3.)*K*K,Aa1+3.*Aa*R1/R)


def test_value_and_tangent_share_nonconformal_primary_ghosts():
    rows=[]
    for n in (24,48,96):
        grid,s=_state(n)
        r=grid.centers;h=grid.dr
        a,b,X,Aa,K,R,A,H,M=_moving_profile(r,0.)
        d=[v.imag/1e-19 for v in _moving_profile(r,1j*1e-19)]
        ad,bd,Xd,Aad,Kd,Rd,Ad,Hd,Md=d
        for k,v in zip(("a","b","X","Aa","K"),(a,b,X,Aa,K),strict=True):
            getattr(s,k)[:]=v
        ng=bind(grid,s)
        s.Lambda[:]=metric_connection_lambda(ng,s)
        vals,rates=_wall_radial_metric_outer_jets(ng,a,b,X,tangent=(ad,bd,Xd))

        # Independent derivative of the complete primary continuation.
        # Push a complex perturbation through each primitive, not through
        # the analytical tangent helper under test.
        rg=grid.r_max+h*np.array([.5,1.5]); ie=1j*1e-19
        yy=lambda u,ud,p: 1.-grid._wall_ghosts(r**3*(1.-(u+ie*ud)**p),2)/rg**3
        ag=yy(a,ad,-.75)**(-4./3.)
        bg=yy(b,bd,1.5)**(2./3.)
        Xg=grid._wall_ghosts(X+ie*Xd,2)
        Avec=np.r_[A[-4:]+ie*Ad[-4:],ag/(Xg*Xg)]
        Rvec=np.r_[R[-4:]+ie*Rd[-4:],rg*np.sqrt(bg)/Xg]
        def diff1(x):return (x[:-4]-8*x[1:-3]+8*x[3:-1]-x[4:])/(12*h)
        def diff2(x):return (-x[:-4]+16*x[1:-3]-30*x[2:-2]+16*x[3:-1]-x[4:])/(12*h*h)
        independent=(diff1(Avec),diff1(Rvec),diff2(Rvec))
        np.testing.assert_allclose(rates,np.imag(independent)/ie.imag,rtol=0,atol=8e-13)
        np.testing.assert_allclose(vals,np.real(independent),rtol=0,atol=9e-13)
        # Freeze only outer ghost tangents, not physical field values.
        badA=np.r_[Ad[-4:],0.,0.];badR=np.r_[Rd[-4:],0.,0.]
        bad=(diff1(badA),diff1(badR),diff2(badR))
        assert max(abs(np.ravel(np.asarray(rates)-bad)))>1e-4

        def read(t):
            aa,bb,xx,aa_s,kk,*_=_moving_profile(r,t)
            g,y=_state(n)
            y.a[:]=aa;y.b[:]=bb;y.X[:]=xx;y.Aa[:]=aa_s;y.K[:]=kk
            gg=bind(g,y);y.Lambda[:]=metric_connection_lambda(gg,y)
            out=native_bssn_constraints(gg,y)
            return np.vstack([out['H'][-2:],out['M'][-2:]])
        # Rebuild the wall map at each side, not just the interior jet.
        def fd(e):return (read(e)-read(-e))/(2.*e)
        numerical=(4.*fd(.0005)-fd(.001))/3.
        measured=read(0.)
        hrate=max(abs(numerical[0]-Hd[-2:]))
        mrate=max(abs(numerical[1]-Md[-2:]))
        hbase=max(abs(measured[0]-H[-2:]))
        mbase=max(abs(measured[1]-M[-2:]))
        A0=A[-2:];R0=R[-2:];dA0=Ad[-2:];dR0=Rd[-2:]
        A1,R1,R2=vals
        B=R2-.5*A1/A0*R1
        Q=1.-R1*R1/A0
        def rate_scalar(jet):
            A1d,R1d,R2d=jet
            Bd=R2d-.5*((A1d/A0-A1*dA0/A0**2)*R1+A1/A0*R1d)
            Qd=-2.*R1*R1d/A0+R1*R1*dA0/A0**2
            return (-4.*(Bd-B*(dA0/A0+dR0/R0))/(A0*R0)
                    +2.*(Qd-2.*Q*dR0/R0)/R0**2)
        extr=-3.*Aa[-2:]*Aad[-2:]+4./3.*K[-2:]*Kd[-2:]
        np.testing.assert_allclose(numerical[0],rate_scalar(rates)+extr,rtol=0,atol=3e-9)
        hrate=max(abs(rate_scalar(rates)+extr-Hd[-2:]))
        frozen_error=max(abs(rate_scalar(bad)+extr-Hd[-2:]))
        assert frozen_error>1e-3
        rows.append((float(hbase),float(mbase),float(hrate),float(mrate),float(frozen_error)))
    # On this genuinely nonconformal case H' has roughly third-order
    # boundary error. Do not impose the conformally flat fourth order.
    assert all(6.<a[2]/b[2]<10. for a,b in zip(rows,rows[1:])),rows
    assert all(min(a[:4])>0 and all(v>u for v,u in zip(a[:4],b[:4])) for a,b in zip(rows,rows[1:])),rows
    return rows


def test_conformally_flat_curved_h_tangent_is_fourth_order():
    errors=[]
    for n in (24,48,96):
        g,s=_state(n); r=g.centers; w=np.pi/12.
        p=1.+np.cos(w*r)
        x=1.+.008*p;x1=-.008*w*np.sin(w*r);x2=-.008*w*w*np.cos(w*r)
        xd=-.02*p;xd1=.02*w*np.sin(w*r);xd2=.02*w*w*np.cos(w*r)
        exact=4.*xd*(x2+2.*x1/r)+4.*x*(xd2+2.*xd1/r)-12.*x1*xd1
        s.X[:]=x
        ng=bind(g,s)
        (A1,R1,R2),(A1d,R1d,R2d)=_wall_radial_metric_outer_jets(
            ng,s.a,s.b,s.X,tangent=(np.zeros(n),np.zeros(n),xd))
        A0=x[-2:]**-2;R0=r[-2:]/x[-2:]
        Ad=-2*A0*xd[-2:]/x[-2:];Rd=-R0*xd[-2:]/x[-2:]
        B=R2-.5*A1/A0*R1
        Q=1.-R1*R1/A0
        Bd=R2d-.5*((A1d/A0-A1*Ad/A0**2)*R1+A1/A0*R1d)
        Qd=-2.*R1*R1d/A0+R1*R1*Ad/A0**2
        found=-4.*(Bd-B*(Ad/A0+Rd/R0))/(A0*R0)+2.*(Qd-2.*Q*Rd/R0)/R0**2
        errors.append(float(max(abs(found-exact[-2:]))))
    assert all(12.<a/b<21. for a,b in zip(errors,errors[1:])),errors
    return errors


if __name__=="__main__":
    items=[(k,f) for k,f in globals().copy().items() if k.startswith('test_')]
    for k,f in items:
        print("PASS",k,f())
    print(len(items),"checks passed")

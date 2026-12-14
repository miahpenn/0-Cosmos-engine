"""Patch B checks. Requires the A gate on the current pinned sources first."""
from dataclasses import replace,asdict
from itertools import product
from math import isfinite,exp
import json,sys
from pinned import load_sources,PIN,pins,here
from resolved import matched,project,rhs,Powers

def require(condition,label):
    if not condition:
        raise RuntimeError(label)

def close(x,y):
    require(isfinite(x) and isfinite(y) and abs(x-y)<=1e-18+1e-10*abs(y),(x,y))

def main():
    receipt = json.loads((here/'A.json').read_text())
    require(receipt['passed'] is True and receipt['pin']==PIN and receipt['blobs']==pins
            and len(receipt['rows'])==19 and len(receipt['faults'])==10
            and all(receipt['faults'].values()) and not any(x['failures'] for x in receipt['rows']),'A gate')
    c = load_sources().cosmos
    p = c.CosmosParams()
    a,H,f,t,m,b,r,z,s = c.state_vector(c.construct_present_day(),p)
    comparisons = []
    for scale,h,phi,pi in product((.5,a,2.),(-H,0.,H),(-.3,f,.6),(-t,t)):
        frac = c.coupled_fraction(phi,p)
        y = (scale,h,phi,pi,frac*(m+s),b,r,z,(1-frac)*(m+s))
        expected = c.cosmos_rhs(y,p)
        require(rhs(c,y,p)==expected,'default changed')
        x = matched(y,p)
        d,info = rhs(c,x,p,enabled=True)
        got = project(x,d,p)+(info['rho'],info['pressure'])
        ref = tuple(expected)+c.cosmos_rho_p(y,p)
        for i,j in zip(got,ref,strict=True):
            close(i,j)
        comparisons.append(dict(state=y,actual=got,expected=ref))
    checks = []
    for q,pi,h in product((.01,1.,100.),(-t,t),(-H,0.,H)):
        x = replace(x,q=q,Pi=pi,H=h,hot=1e-5)
        base,base_info = rhs(c,x,p,enabled=True)
        for power in (Powers(1e-8),Powers(returned=2e-8),Powers(to_cold=3e-8),Powers(3e-8,1e-8,2e-8)):
            d,info = rhs(c,x,p,enabled=True,powers=power)
            u = exp(-2*p.beta_D*x.phi)
            trace = x.hot/(1+q*q/(2*u*x.a*x.a))
            close(info['hot_charge'],p.beta_D*trace)
            close(info['hot_pressure'],(x.hot-trace)/3)
            close(d.Pi,-3*h*pi-c.dV_dphi(x.phi,p)+p.beta_D*(trace+x.cold+3*u*x.stone/(1+3*u)))
            net = power.returned-power.emitted
            close(d.stone-base.stone,net)
            close(d.hot-base.hot,-net-power.to_cold)
            close(d.cold-base.cold,power.to_cold)
            close(d.J*x.stone/x.J,net)
            residual = (d.stone+d.hot+d.cold+d.baryon+d.radiation+d.shear
                        +pi*(d.Pi+c.dV_dphi(x.phi,p))+3*h*(info['rho']+info['pressure']))
            close(residual,0.)
            checks.append(dict(state=asdict(x),power=asdict(power),rhs=asdict(d),ledger=info,residual=residual))
    rejected = []
    for label,state,kw in [('duplicate dust',x,dict(enabled=True,retained_dust=m)),
                           ('legacy vector',y,dict(enabled=True)),('implicit opt-in',x,{}),
                           ('empty donor',replace(x,hot=0.),dict(enabled=True,powers=Powers(returned=1e-8)))]:
        try:
            rhs(c,state,p,**kw)
        except ValueError:
            rejected.append(label)
        else:
            raise RuntimeError(label)
    print(json.dumps(dict(pin=PIN,blobs=pins,python=sys.version,passed=True,comparisons=comparisons,
                          hot=checks,rejected=rejected),allow_nan=False,indent=2))

if __name__=='__main__':
    main()

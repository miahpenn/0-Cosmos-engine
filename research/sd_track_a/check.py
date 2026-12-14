"""Pinned synthetic and saved-row checks. No production or field evolution."""
from dataclasses import replace
from hashlib import sha256
from itertools import product
import json
from math import exp, isfinite, sqrt
from pathlib import Path
import re

from .supplement import recovery, signed_checks, stop_at_boundary
from research.sd_exchange.pinned import load_sources
from research.sd_track_a.model import (
    Cohort,Held,State,evaluate,from_legacy,midpoint,project_legacy,supplied_mixture,
)

ROOT = Path(__file__).resolve().parents[2]
X2 = ROOT/'research/sd_x2_held'
ARCHIVE = ROOT/'results/sd-dark-matter-2026-11-16/f_D.txt'


def require(ok,msg):
    if not ok:
        raise AssertionError(msg)


def same(a,b,atol=1e-18,rtol=1e-10):
    require(isfinite(a) and isfinite(b) and abs(a-b)<=atol+rtol*abs(b),(a,b))


def digest(path,expected):
    data=path.read_bytes()
    require(sha256(data).hexdigest()==expected,path.name)
    return data


def check_faults(observed, expected):
    for k,v in expected.items():
        same(observed[k],v)
    for changes in ({'held_x2':0.}, {'d_birth_x2':0.},
                    {'d_birth_x2':-observed['d_birth_x2']},
                    {k:2*observed[k] for k in ('held_x2','d_birth_x2')}):
        try:
            for k,v in expected.items():
                same((observed|changes)[k],v)
        except AssertionError:
            pass
        else:
            raise AssertionError(changes)
    return 4


def main():
    cos=load_sources().cosmos
    p=cos.CosmosParams()
    legacy=cos.state_vector(cos.construct_present_day(),p)
    _,H,f,t,m,b,r,z,s=legacy
    ncase=0
    for a,h,phi,tau in product((.5,1.,2.),(-H,0.,H),(-.3,f,.6),(-t,t)):
        frac=cos.coupled_fraction(phi,p)
        y=(a,h,phi,tau,frac*(m+s),b,r,z,(1-frac)*(m+s))
        ref=cos.cosmos_rhs(y,p)
        require(evaluate(cos,y,p)==ref,'flag-off changed')
        x=from_legacy(y,p)
        dx=evaluate(cos,x,p,enabled=True)
        for o,v in zip(project_legacy(x,dx,p)+(dx.rho,dx.pressure),
                       tuple(ref)+cos.cosmos_rho_p(y,p),strict=True):
            same(o,v)
        ncase+=1

    # Independent phase-space oracle: direct fixed-q differentiation of E.
    x=State((1.4,H,.12,t,b,r,z),free_s=(Cohort(2e-6,0.),),
            cold_d=(Cohort(4e-6,0.),),hot_d=(Cohort(3e-6,1.2),Cohort(2e-6,.6)))
    mixed_fixture = x
    g=evaluate(cos,x,p,enabled=True)
    a,_,f,pi,*_=x.background
    eps=1e-5
    def energy(group,phi,is_s):
        u=exp(-2*p.beta_D*phi)
        return sum(c.weight*sqrt((c.q/a)**2+(1+3*u if is_s else 2*u)) for c in group)/a**3
    for key in ('free_s','cold_d','hot_d'):
        group=getattr(x,key)
        same(g.sectors[key][0],energy(group,f,key=='free_s'))
        finite=-(energy(group,f+eps,key=='free_s')-energy(group,f-eps,key=='free_s'))/(2*eps)
        same(g.sectors[key][2],finite,atol=1e-16,rtol=1e-7)
    split=replace(x,hot_d=(Cohort(1e-6,1.2),Cohort(2e-6,1.2),x.hot_d[1]))
    for v,w in zip(evaluate(cos,split,p,enabled=True).sectors['hot_d'],g.sectors['hot_d'],strict=True):
        same(v,w)
    cold=Cohort(2e-6,0.)
    both=evaluate(cos,replace(x,hot_d=(cold,),cold_d=(cold,)),p,enabled=True)
    require(both.sectors['hot_d']==both.sectors['cold_d'],'exact q=0 limit')
    near=evaluate(cos,replace(x,hot_d=(replace(cold,q=1e-7),),cold_d=(cold,)),p,enabled=True)
    for v,w in zip(near.sectors['hot_d'],near.sectors['cold_d'],strict=True):
        same(v,w)

    for state,kwargs in ((x,{}),(legacy,{'enabled':True}),
                         (x,{'enabled':True,'retained_legacy_dust':1e-9}),
                         (x,{'enabled':True,'x2_clock':1.}),
                         (replace(x,cold_d=(Cohort(1e-6,1.),)),{'enabled':True}),
                         (replace(x,free_s=(Cohort(1e-6,1.),)),{'enabled':True})):
        try:
            evaluate(cos,state,p,**kwargs)
        except ValueError:
            pass
        else:
            raise AssertionError('bad ownership or mode accepted')

    # #508 readback of the saved means, not a calibration to the model.
    rows=digest(ARCHIVE,'5c94595b727dc1f8cb677d6db6edbce6776164e9922c89de39e3ff225e1fb139').decode()
    # Use named archive sections, not the numerical values, to select the six curved labels.
    sections=re.split(r'^=== ',rows,flags=re.M)
    selected=[section for section in sections
              if section.split(':',1)[0] in {
                'u_x20_cold.npz','u_x15_cold.npz','u36_x20_cold.npz',
                'u16_x20_cold.npz','ui_x20_cold.npz','f_x20.npz','f_x15.npz'}]
    # Archive reproduction below uses explicit labels and independently recorded window set.
    require(selected,'missing #508 rows')
    report={}
    for section in selected:
        name=section.split(':',1)[0]
        means=[]
        for line in section.splitlines():
            if re.match(r'^\s+window t = (13-30|30-54):',line):
                means.extend(float(x) for x in re.findall(r'averaged series mean ([0-9.]+)',line))
        if means:
            report[name]=means
    require(len(report)==7 and sum(map(len,report.values()))==36,'incomplete archive windows')
    values=[v for row in report.values() for v in row]
    require((min(values),max(values))==(.7558,.7711),'archive means changed')

    digest(X2/'knots.json','7fdabad29cee460a7435a654c5bb13e78801cf19bc44704181fc17f72e2a513a')
    digest(X2/'law.py','d097fb713065f4243487332018aa3d69f305be5737176052d5f96e0c2fc49a8c')
    receipt=json.loads(digest(X2/'receipt.json','6a95569b6beb07a0190c24767ae8f4173a10cab4a91a763c1badf677ae5f1cbc'))
    from research.sd_x2_held.law import J0,E0,Eu0
    weight=receipt['weight']
    y0=State((1.,sqrt(receipt['initial_energy']/3),0.,t,b,r,z),
             held=Held(weight,J0))
    stone=evaluate(cos,y0,p,enabled=True)
    require(stone.power==stone.Jdot==stone.birth_rate==0.,'default X2 active')
    w=weight*E0
    eq=replace(y0,held=None,free_s=(Cohort(w/2,0.),))
    sea=evaluate(cos,eq,p,enabled=True)
    same(stone.rho,sea.rho)
    shift=p.beta_D*(2*Eu0/E0-.75)*w
    require(shift>0 and abs(shift)>1e-18,'uninformative non-equivalence fixture')
    same(stone.background[3]-sea.background[3],shift)

    u0=exp(-2*p.beta_D*legacy[2])
    cold=(m+s)*p.dr_share_today/sqrt(u0)
    y0=replace(y0,cold_d=(Cohort(cold/sqrt(2),0.),))
    chart=[]
    legacy_default=evaluate(cos,legacy,p)
    for frac in (0.,.5,1.):
        init=supplied_mixture(legacy,p,held_fraction=frac,J=J0 if frac else None)
        q=evaluate(cos,init,p,enabled=True)
        same(q.rho,cos.cosmos_rho_p(legacy,p)[0])
        _,_,phi,*_=init.background
        u=exp(-2*p.beta_D*phi)
        from research.sd_x2_held.law import family
        E,_,Eu,_=family(J0,u)
        # Independent reference uses the original cold weights, not the new bins.
        ref=from_legacy(legacy,p)
        Ns=ref.free_s[0].weight
        S=Ns*sqrt(1+3*u)/init.background[0]**3
        want=frac*p.beta_D*(2*u*Eu/E-3*u/(1+3*u))*S
        same(q.background[3]-legacy_default[3],want)
        chart.append(dict(held_fraction=frac,Pi_shift=want,
                          coupled_fraction=sum(v[2] for v in q.sectors.values())/(p.beta_D*(m+s))))
    for kwargs in ({'held_fraction':1.,'J':1.},{'held_fraction':1.1,'J':J0},
                   {'held_fraction':.5}):
        try:
            supplied_mixture(legacy,p,**kwargs)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid mixture')
    outside=replace(y0,background=(1.,H,1.,t,b,r,z))
    try:
        evaluate(cos,outside,p,enabled=True)
    except ValueError:
        pass
    else:
        raise AssertionError('held evaluation extrapolated')

    # Bounded matched control in common projected coordinates, as in #645.
    def projected(v):
        a,_,phi,_,c,*_,s=v
        u=exp(-2*p.beta_D*phi)
        S=(1+3*u)*s
        D=c-3*u*s
        bg=v[:4]+v[5:8]
        x=State(bg,free_s=(Cohort(a**3*S/sqrt(1+3*u),0.),),
                cold_d=(Cohort(a**3*D/sqrt(2*u),0.),))
        return project_legacy(x,evaluate(cos,x,p,enabled=True),p)

    def step(f,v,dt):
        mid=tuple(o+dt*k/2 for o,k in zip(v,f(v),strict=True))
        return tuple(o+dt*k for o,k in zip(v,f(mid),strict=True))

    bounded=0
    for row in receipt['runs']:
        n=row['X2']['summary']['N']
        x=ref=tuple(legacy)
        for _ in range(n):
            x=step(projected,x,1/n)
            ref=step(lambda v:cos.cosmos_rhs(v,p),ref,1/n)
            for v,w in zip(x,ref,strict=True):
                same(v,w)
            bounded+=1

    carried = recovery(cos, p, legacy, step, require)
    mixed = replace(mixed_fixture, held=y0.held)
    faults = [signed_checks(cos, p, replace(mixed, background=(1.4,H,.12,sign*t,b,r,z)),
                            same, require) for sign in (-1, 1)]
    boundary = stop_at_boundary(cos, p, y0, require)

    cases=[]
    for saved in receipt['runs']:
        ref=saved['X2']['summary']
        N=ref['N']; y=y0
        cumulative=0.; debit=credit=red=mass=0.
        flags=0
        worst=0.
        for j in range(N):
            y,start,mid,end=midpoint(cos,y,p,1/N,x2_clock=1.)
            row=saved['X2']['steps'][j]['mid']
            legs=mid.ledger()
            same(legs['scalar_credit'], -sum(legs[k][0] for k in mid.sectors))
            vol=mid.a**3
            expected={'held_x2':-weight*row['P']/vol,'d_birth_x2':weight*row['P']/vol}
            for k in expected:
                same(legs[k],expected[k])
            if j==0:
                flags=check_faults(legs,expected)
            same(y.hot_d[-1].weight*sqrt((y.hot_d[-1].q/mid.a)**2+2*row['u']),mid.hot_credit/N)
            same(y.hot_d[-1].q,row['legs']['q'],atol=1e-12)
            same(mid.sectors['hot_d'][2]*vol,row['legs']['hot_source'])
            same(mid.sectors['hot_d'][1]*vol,row['hot_pressure'])
            debit+=mid.stone_debit/N
            credit+=mid.hot_credit/N
            cumulative+=3*mid.H*vol*mid.pressure/N
            rho,pressure,Q=mid.sectors['hot_d']
            red-=3*mid.H*vol*pressure/N
            mass-=mid.phi_dot*vol*Q/N
            worst=max(worst,abs(end.rho*end.a**3-receipt['initial_energy']+cumulative)/receipt['initial_energy'])
        a,H,f,t,*_=y.background
        for v,w in zip((a,H,f,t,y.held.J),ref['endpoint'],strict=True):
            same(v,w,atol=1e-14)
        require(len(y.hot_d)==N,'cohort cardinality')
        hot=end.sectors['hot_d'][0]*a**3
        same(hot,ref['hot'])
        same(credit,ref['emitted'])
        same(debit,-credit)
        err=(end.rho*a**3-receipt['initial_energy']+cumulative)/receipt['initial_energy']
        hot_err=abs(hot-credit-red-mass)/credit
        require(worst<=(2e-8 if N==128 else 1e-6) and (N!=128 or hot_err<1e-6),'bounded ledger')
        cases.append(dict(steps=N,energy_relative=err,worst_energy_relative=worst,hot_relative=hot_err,faults=flags))
    result=dict(carried=carried, signed_faults_by_pi=faults, boundary=boundary, A3=ncase,matched_steps=bounded,composition=chart,non_equivalence_shift=shift,archive_means=report,X2=cases)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()

"""Standalone manufactured P4 consumer. No repository or integration imports."""
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict
from math import sqrt, pi
import json
import sys

def read(root, name):
    return json.loads((root / name).read_text())

@dataclass(frozen=True)
class Bin:
    owner: tuple
    species: str
    energy: Q
    speed: Q
    mu: Q

def cell(streams, G=Q(1), H=Q(1), a=Q(1), shift=Q(0), Pi=Q(0), phi_r=Q(0), u=Q(1)):
    if len({x.owner for x in streams}) != len(streams):
        raise ValueError("duplicate owner")
    V = sqrt(G)*H
    raw = defaultdict(Q, {k: Q(0) for k in ("rest","E","Sh","Pr","Pt","Fr","Ft","charge")})
    for x in streams:
        e,v,mu = x.energy,x.speed,x.mu
        vr=v*mu
        p_t=e*v*v*(1-mu*mu)/2
        factor=1-v*v
        b = Q(-1,25)*(3*u/(1+3*u) if x.species=="S" else 1)
        for k,w in dict(rest=e*sqrt(factor), E=e, Sh=e*vr, Pr=e*vr*vr,
                        Pt=p_t, Fr=e*vr**3, Ft=p_t*vr, charge=b*e*factor).items():
            raw[k]+=w
    E,Sh,Pr,Pt,C = (raw[k] for k in ("E","Sh","Pr","Pt","charge"))
    cov_s=sqrt(G)*Sh
    energy=-V*a*C*Pi
    momentum=-V*a*C*phi_r
    # Convert source density at the consumer boundary, not on each stream.
    kap=8*pi
    geo={"rho":float(E)/kap,"j":cov_s/kap,"Pr":float(Pr)/kap,"Pt":float(Pt)/kap}
    return dict(raw={k:float(v) for k,v in raw.items()},
        matter=dict(Sr=cov_s, E_flux=V*(a*Sh/sqrt(G)-shift*E),
                    Sr_flux=V*(a*Pr-shift*cov_s), exchange_E=energy, exchange_Sr=momentum),
        scalar=dict(force=a*C, exchange_E=-V*(-a*C*Pi), exchange_Sr=-V*(-a*C*phi_r)),
        geometry=dict(**geo, K_rate=4*pi*a*(geo["rho"]+geo["Pr"]+2*geo["Pt"]),
                      Aa_rate=-16*pi*a*(geo["Pr"]-geo["Pt"])/3))

def raw_point_fixtures(root):
    ab=read(root,"P4-witness-v1.json")
    cd=read(root,"P4-angular-witness-v1.json")
    sp=read(root,"P4-species-witness-v1.json")
    for label in ("A","B"):
        yield label,[Bin(("int",4,i),"D",Q(e),abs(Q(v)),Q(-1 if v.startswith("-") else 1))
                     for i,(e,v) in enumerate(ab[label]["streams"])], {}
    for label in ("C","D"):
        streams=[Bin(("int",4,i),"D",Q(e),Q(cd["speed"]),Q(mu))
                 for i,(e,mu) in enumerate(cd[label]["bins"])]
        m=cd["metric"]
        p=dict(G=Q(m["gamma_rr"]),H=Q(m["gamma_theta_theta"]),a=Q(m["lapse"]),
               shift=Q(m["radial_shift"]),Pi=Q(m["Pi"]),phi_r=Q(m["dphi_dr"]))
        yield label,streams,p
        for f in ("shift","Pi","phi_r"):
            yield label+"."+f,streams,{**p,f:-p[f]}
    for i,r in enumerate(sp["rows"]):
        f=Q(r["free_S_energy_fraction"])
        yield "species"+str(i),[Bin(("int",4,j),kind,e,Q(0),Q(0))
                for j,(kind,e) in enumerate((("S",f),("D",1-f))) if e],{"u":Q(sp["u"])}
    yield "empty",[],{}

def face(left,right):
    c,shift=Q(9,20),Q(9,80)
    out=[]
    for sign, donor in ((1,left),(-1,right)):
        for stream,energy,mu in donor:
            w=c*mu-shift
            if sign*w<=0:
                continue
            # Discrete face fixture: m=2, speed=3/5, hence epsilon=5/2.
            eps,m,p=Q(5,2),Q(2),3*mu
            n=energy/eps
            out.append((sign,stream,(w*n,w*n*m,w*energy,w*n*p)))
    return out

class Book:
    def __init__(self):
        self.accepted=((),())
        self.seen=set()
    def start(self,trial):
        if trial in self.seen:
            raise ValueError("trial already used")
        self.seen.add(trial)
        return Trial(self,trial)

class Trial:
    def __init__(self,book,tid):
        self.book,self.tid=book,tid
        self.face,self.exchange={},{}
        self.closed=False
    def add(self,ledger,key,value):
        if self.closed:
            raise ValueError("closed trial")
        if key in ledger:
            self.closed=True
            raise ValueError("duplicate event")
        ledger[key]=value
    def transfer(self,domain,stage,face_id,donor,stream,direction,rates,boundary=False):
        external=donor=="EXTERNAL"
        if external != (boundary and direction==-1):
            self.closed=True
            raise ValueError("invalid boundary donor")
        k=(domain,self.tid,stage,face_id,donor,stream,direction)
        self.add(self.face,k,(tuple(-x for x in rates),rates))
    def work(self,domain,stage,cell_id,stream,amount):
        self.add(self.exchange,(domain,self.tid,stage,cell_id,stream),(amount,-amount))
    def commit(self):
        if self.closed:
            raise ValueError("closed trial")
        a,b=self.book.accepted
        self.book.accepted=(a+tuple(self.face.items()),b+tuple(self.exchange.items()))
        self.closed=True

def expect_refused(f,reason):
    try:
        f()
    except ValueError as exc:
        if str(exc)==reason: return True
        raise
    raise AssertionError("expected refusal")

def ledger_controls(root,rates):
    raw=read(root,"identity.json")
    rows=raw["rows"]
    if len({tuple(r[k] for k in raw["ownership_key"]) for r in rows})!=len(rows):
        raise ValueError("duplicate fixture owner")
    r=rows[0]
    domain,donor,stream=r["domain"],r["cell"],r["stream_id"]
    b=Book()
    def stage(t):
        t.transfer(domain,1,"f45",donor,stream,1,rates)
        t.work(domain,1,donor,stream,Q(1,8))
    first=b.start("initial")
    stage(first)
    first.commit()
    before=str(b.accepted).encode()
    bad=b.start("bad")
    stage(bad)
    duplicate=expect_refused(lambda:bad.work(domain,1,donor,stream,Q(1,8)),"duplicate event")
    blocked=expect_refused(bad.commit,"closed trial")
    unchanged=str(b.accepted).encode()==before
    good=b.start("next")
    stage(good)
    good.commit()
    replay=expect_refused(good.commit,"closed trial")
    count=tuple(map(len,b.accepted))
    legs=b.accepted[0][-1][1]
    boundary=b.start("boundary")
    missing=expect_refused(lambda:boundary.transfer(domain,1,"edge",donor,stream,-1,rates,True),"invalid boundary donor")
    return dict(duplicate=duplicate,closed_refused=blocked,unchanged=unchanged,
                recommit_refused=replay,counts=count,anti=tuple(-x for x in legs[0])==legs[1],
                distinct_mass_number=legs[1][0]!=legs[1][1],invalid_inflow=missing,
                owner_count=len(rows))

def main(root):
    cases={name:cell(streams,**p) for name,streams,p in raw_point_fixtures(root)}
    pairs={}
    fixture=[("wide",Q(1),Q(5,8)),("narrow",Q(1,2),Q(3,4))]
    for key,mu,f in fixture:
        rows=face([("L",f,mu),("grazing",Q(1),Q(1,4))],[("R",1-f,-mu)])
        pairs[key]={str(s):[str(x) for x in r] for s,_,r in rows}
        pairs[key]["donors"]=[k for _,k,_ in rows]
    rows=face([("L",Q(5,8),Q(1))],[("R",Q(3,8),Q(-1))])
    return dict(point=cases,face=pairs,ledger=ledger_controls(root,rows[0][2]))

if __name__=="__main__":
    print(json.dumps(main(Path(sys.argv[1])),sort_keys=True,indent=2,default=float,allow_nan=False))

"""Additional manufactured P4 checks; no engine imports."""
from fractions import Fraction as Q
from math import pi,isclose
from consume import cell,Bin
import json

# Normalize by face volume and c. Exact supported integral at z=0, k=0.
def antiderivative(mu,b):
    return mu**2/4 + b*mu**3/6
def integrate(lo,hi,b):
    return antiderivative(Q(hi),Q(b))-antiderivative(Q(lo),Q(b))
first=(integrate(0,1,Q(1,2)), integrate(-1,0,0))
second=(integrate(0,1,0), integrate(-1,0,Q(1,2)))
assert first==(Q(1,3),Q(-1,4)) and second==(Q(1,4),Q(-1,6))
assert sum(first)==sum(second)==Q(1,12) and first!=second

# Nonzero covariant momentum witness: sqrt(G)=2; raw S_r=6/5; j=S_r/kappa.
beam=Bin(("interior",4,"D/1"),"D",Q(1),Q(3,5),Q(1))
row=cell([beam],G=Q(4),H=Q(9))
geo=row["geometry"]
kap=8*pi
assert isclose(row["matter"]["Sr"],6/5)
assert isclose(geo["j"],(6/5)/kap)
assert not isclose(geo["j"],(3/10)/kap)  # wrong index: S^r = S_r/G
# Inject extra kappa at geometry boundary. Both curvature rates must fail.
def k(g):return 4*pi*(g['rho']+g['Pr']+2*g['Pt'])
def aa(g):return -16*pi*(g['Pr']-g['Pt'])/3
extra={key:geo[key]/kap for key in ("rho","j","Pr","Pt")}
for f,target in ((k,Q(17,25)),(aa,Q(-6,25))):
    reference=float(target)
    band=1e-13+1e-12*abs(reference)
    assert abs(f(geo)-reference)<=band
    assert abs(f(extra)-reference)>band and isclose(f(geo)/f(extra),kap)
print(json.dumps(dict(smooth_pairs=[[str(n) for n in p] for p in (first,second)], net="1/12",
      j_lower=geo["j"], wrong_index_refused=True, double_kappa_rejected=["K","Aa"]),indent=2))

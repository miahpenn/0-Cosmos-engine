"""Compare frozen output with paper witnesses; producer is never imported."""
import json
from fractions import Fraction as Q
from math import isfinite,sqrt,pi
from pathlib import Path
from hashlib import sha256
import sys

path=Path(sys.argv[1]); data=json.loads(path.read_text()); p=data["point"]
results=[]
def check(key,x,y):
    good=isfinite(float(x)) and abs(float(x)-float(y))<=1e-13+1e-12*abs(float(y))
    results.append((key,good))
def exact(key,x,y): results.append((key,x==y))
def witness(name): return json.loads(Path(name).read_text())
a=witness("P4-witness-v1.json"); c=witness("P4-angular-witness-v1.json"); s=witness("P4-species-witness-v1.json")
def raw(case):return p[case]["raw"]
def trace(row):return row["E"]-row["Pr"]-2*row["Pt"]
for k in ("A","B"):
    row=raw(k)
    for f,v,t in zip(("rest","E","Sh","Pr","Pt","trace"),
                     [*(row[f] for f in ("rest","E","Sh","Pr","Pt")),trace(row)],
                     a[k]["expected"],strict=True):
        check(k+"."+f,v,Q(t))
for k,target in (("K_rate","K_rate_over_lapse"),("Aa_rate","Aa_rate_over_lapse")):
    check("A-B."+k,p["A"]["geometry"][k]-p["B"]["geometry"][k],Q(a["A_minus_B"][target]))
for case in ("C","D"):
    R=raw(case); pp=p[case]
    for f,t in dict(rest="rest_density",E="energy",Sh="radial_momentum",Pr="radial_pressure",Pt="each_tangential_pressure").items():
        check(case+"."+f,R[f],Q(c["common"][t]))
    check(case+".trace",trace(R),Q(c["common"]["trace_factor"]))
    for f,t in (("Fr","radial_pressure_flux"),("Ft","each_tangential_pressure_flux")):
        check(case+"."+f,R[f],Q(c[case][t]))
    mt=c["both_for_D_species"]
    check(case+".charge",R["charge"],Q(mt["charge"]))
    for f,t in dict(E_flux="energy_flux",Sr_flux="covariant_momentum_flux",exchange_E="matter_energy_exchange",exchange_Sr="matter_covariant_momentum_exchange").items():
        check(case+"."+f,pp["matter"][f],Q(mt[t]))
    check(case+".scalar.force",pp["scalar"]["force"],Q(mt["Pi_forcing"]))
    for sf in ("exchange_E","exchange_Sr"):
        check(case+".cancel."+sf,pp["scalar"][sf]+pp["matter"][sf],0)
    for key in ("rho","j","Pr","Pt"):
        v={"rho":R["E"],"j":2*R["Sh"],"Pr":R["Pr"],"Pt":R["Pt"]}[key]
        check(case+".geometry."+key,pp["geometry"][key],v/(8*pi))
    for flip,fields in (("shift",{"E_flux"}),("Pi",{"exchange_E"}),("phi_r",{"exchange_Sr"})):
        out=p[case+"."+flip]
        for key in ("E_flux","Sr_flux","exchange_E","exchange_Sr"):
            check(case+"."+flip+"."+key,out["matter"][key],pp["matter"][key]*(-1 if key in fields else 1))
        check(case+"."+flip+".Pi_forcing",out["scalar"]["force"],pp["scalar"]["force"])
for i,r in enumerate(s["rows"]):
    row=raw("species"+str(i))
    for f,t in (("rest","rest_density"),("E","energy"),("Sh","radial_momentum"),("Pr","radial_stress"),("Pt","each_transverse_stress")):
        check("species"+str(i)+"."+f,row[f],Q(s["common"][t]))
    check("species"+str(i)+".charge",row["charge"],Q(r["charge"]))
for sector,values in p["empty"].items():
    for k,v in values.items(): exact("empty."+sector+"."+k,v,0)
F=data["face"]
for key,mag in (("wide",Q(27,128)),("narrow",Q(27,320))):
    fo,fi=[Q(F[key][i][2]) for i in ("1","-1")]
    exact(key+".out",fo,mag)
    exact(key+".in",fi,-mag)
    exact(key+".net",fo+fi,0)
    exact(key+".donors",F[key]["donors"],["L","R"])
wide=Q(F["wide"]["1"][2]); narrow=Q(F["narrow"]["1"][2])
exact("swap_is_rejected",wide!=narrow,True)
exact("swap_preserves_net",wide-wide==narrow-narrow,True)
ledger=data["ledger"]
for k in ("duplicate","closed_refused","unchanged","recommit_refused","anti","distinct_mass_number","invalid_inflow"):
    exact("ledger."+k,ledger[k],True)
exact("ledger.owner_count",ledger["owner_count"],2)
exact("ledger.counts",ledger["counts"],[2,2])
failure=[k for k,res in results if not res]
print(json.dumps({"readback_sha256":sha256(path.read_bytes()).hexdigest(),"checks":len(results),"failure":failure},indent=2))
if failure: sys.exit(1)

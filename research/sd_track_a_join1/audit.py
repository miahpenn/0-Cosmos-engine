"""Read only the three pinned evidence archives; never load or run their code."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import zipfile

from .table import HERE, J_LO, J_HI, U_SEAM, U_HI, family

ARCHIVES = (
    "9c36429720bdd6bb47b24304dc1c82cd830adacd7280c19b9b7cc8da6d183a5c",
    "f9c6919fec11ebe28ccdd6b68570f8ba71eef3f732928c2f0a0b1756c7aa9dc5",
    "64237f7546b85d0143192b322c2ee433b2fcadf20cd1f90ff11d8ed26bd9998c",
)
SHARES, CLOCKS, GRIDS = (50,100), (.5,1,2), range(4)


def need(ok, detail):
    if not ok:
        raise ValueError(f"JOIN1 evidence mismatch: {detail}")


def pin(path, digest):
    with open(path,"rb") as f:
        need(hashlib.file_digest(f,"sha256").hexdigest()==digest, Path(path).name)


def obj(z, key):
    return json.loads(z.read(key))


def rows(z, key):
    return csv.DictReader(io.StringIO(z.read(key).decode()))


def interval(d, baseline):
    width=2*max(abs(d[-1]-d[-2]),abs(d[-2]-d[-3]))+2e-13*abs(baseline)
    need((min(d[-3:])>0 or max(d[-3:])<0) and abs(d[-1])>width,
         "unresolved signed shift")
    return d[-1],width


def divide(x,y):
    a,ea=x
    b,eb=y
    need(abs(b)>eb, "ratio denominator includes zero")
    q=[(a+i*ea)/(b+j*eb) for i,j in itertools.product((-1,1),repeat=2)]
    return a/b,min(q),max(q)


def check_births(tape, arm):
    last=arm["last"]
    es,losses,end=[],[],[]
    previous_u = None
    for row in csv.DictReader(io.StringIO(tape.decode())):
        a,u,w,h,n,q=(float(row[k]) for k in ("birth_a","birth_u","omega","h","weight","q"))
        need((previous_u is None or previous_u < u) and .98 <= u <= U_HI,
             "saved birth u ordering or support")
        previous_u = u
        need(min(a,u,w,h,n,q)>0 and math.isclose(q*q/a**2+2*u,4*w*w,rel_tol=1e-13),
             "birth mass shell")
        es.append(2*n*w)
        losses.append(2*n/arm["W"])
        end.append(n*math.hypot(q/last["a"],math.sqrt(2*last["u"])))
    e=math.fsum(es)
    final=math.fsum(end)
    need(len(es)==last["n"] and e>0, "birth count")
    need(max(abs(e-last["credit"]),abs(e+last["debit"]),abs(final-last["hot"]))<1e-10*e,
         "signed energy legs and final hot energy")
    need(abs(math.fsum(losses)-last["action"])<1e-6*last["action"], "action debit")
    need(abs(final-e-last["redshift"]-last["hot_mass"])<1e-6*e, "hot closure")
    return len(es)


def verify(on1, qual, cont):
    ref=obj(on1,"off1-record.json")
    need(on1.read("off1-record.json")==cont.read("off1-record.json"),"OFF1 reference")
    right=(HERE/"right.json").read_bytes()
    need(right==qual.read("right.json")==cont.read("right.json"),"table bytes")
    checks=list(rows(qual,"tests.csv"))
    need(len(checks)==660 and all(x["pass"]=="True" and float(x["error"])<=float(x["limit"])
                                 for x in checks),"static qualification")
    # Recheck the assembled callable at the archived independent HB probes.
    slots={"direct_E":0,"direct_w":1,"direct_Eu":2,"direct_P":3,
           "HB_fd_5":2,"HB_fd_10":2}
    for probe in checks:
        slot=slots.get(probe["key"])
        if slot is not None:
            value=family(float(probe["J"]),float(probe["u"]))[slot]
            need(abs(value/float(probe["reference"])-1)<=float(probe["limit"]),
                 "callable versus independent HB probe")
    anchors={}
    for obs in ("H","phi"):
        old=[x for x in rows(on1,"shifts.csv") if int(x["share"])==100 and
             float(x["clock"])==1 and float(x["A"])==1.11 and x["observable"]==obs]
        need(len(old)==1,"ON1 anchor missing")
        anchor=old[0]
        v,b=float(anchor["on"]),float(anchor["off"])
        need(anchor["resolved"]=="True" and float(anchor["ppm"])==(v-b)/b*1e6,
             "ON1 anchor arithmetic")
        anchors[obs]=float(anchor["ppm"])
    arms={}
    births=0
    prior_births=0
    for s,g in itertools.product(SHARES,GRIDS):
        key=f"off{s}_g{g}"
        off=arms[s,None,g]=obj(cont,f"out/{key}.json")
        need(off["clock"] is None and off["sh"]==s,key)
        tape=list(rows(cont,f"out/{key}.csv"))
        need(not tape,"OFF births")
        rr=[st["arms"][str(s)] for st in ref["grids"][g]["stations"]]
        need(len(rr)==23,"OFF1 station coverage")
        for current,previous in zip(off["stations"][:23],rr,strict=True):
            for k in ("t","a","A","H","phi","Pi","u","rho","steps"):
                need(current["n" if k=="steps" else k]==previous[k],"OFF prefix")
        for x in off["stations"]+[off["last"]]:
            need(x["J"]==ref["J"] and all(x[k]==0 for k in
                 ("hot","debit","credit","action","integral_loss","redshift","hot_mass")),
                 "OFF fixed action and zero X2")
        for c in CLOCKS:
            key=f"on{s}_c{c}_g{g}"
            oldkey=f"s{s}_c{c}_g{g}"
            on=arms[s,c,g]=obj(cont,f"out/{key}.json")
            need(on["clock"]==c and on["sh"]==s,key)
            for ext in (".json",".csv"):
                need(cont.read("prev/"+oldkey+ext)==on1.read(oldkey+ext),"external ON1 provenance")
            old=obj(on1,oldkey+".json")
            need(old["stop"]=="u outside table" and old["last"]["u"]<=U_SEAM
                 and old["trial"]["u"]>U_SEAM,"ON1 coverage exit")
            need(len(old["stations"])==23 and on["stations"][:23]==old["stations"],
                 "ON station prefix")
            tape=cont.read(f"out/{key}.csv")
            need(tape.startswith(on1.read(oldkey+".csv")),"ON birth prefix")
            prior_births+=check_births(on1.read(oldkey+".csv"),old)
            births+=check_births(tape,on)
            need(all(l["J"]>r["J"] for l,r in itertools.pairwise(on["stations"])),
                 "ON action not decreasing")
    peak=0.
    for (_,c,g),arm in arms.items():
        need(arm["dt"]==.008/2**g and arm["stop"]=="horizon" and
             arm["trial"] in ({},None) and arm["last"]["A"]==1.2 and
             len(arm["stations"])==41,"horizon stop")
        for j,x in enumerate(arm["stations"]):
            need(abs(x["a"]/(ref["y0"][0]*(1+j/200))-1)<=2e-14,"station matching")
        stations=arm["stations"]
        need(all(l["u"] < r["u"] for l,r in itertools.pairwise(stations)),
             "saved station u ordering")
        need(stations[22]["u"] < arm["first_join"]["u"] <= stations[23]["u"]
             and stations[-1]["u"] == arm["last"]["u"], "saved join ordering")
        for state in [arm["first_join"],arm["last"],*stations[23:]]:
            need(J_LO<=state["J"]<=J_HI and U_SEAM<state["u"]<=U_HI,"recorded JOIN1 coverage")
        need(max(arm["peakStep"],arm["peakTotal"])<=(2e-8 if g==3 else 1e-6),
             "total energy")
        if g==3:
            peak=max(peak,arm["peakTotal"])
            need(arm["peakC"]<=1e-8,"constraint")
            if c:
                need(max(abs(arm["last"][k]) for k in ("held_err","hot_err","action_err"))<=1e-6,
                     "finest sector ledger")
    post=[j for j in range(41) if all(arm["stations"][j]["u"]>U_SEAM for arm in arms.values())]
    need(post==list(range(23,41)),"shared post-join stations")
    archived={(int(r["share"]),r["obs"],r["pair"],int(r["j"])):r for r in rows(cont,"ratios.csv")}
    count=0
    final={}
    for s,obs,(c1,c0),j in itertools.product(SHARES,("H","phi"),((1,.5),(2,1),(2,.5)),post):
        off=[arms[s,None,g]["stations"][j] for g in GRIDS]
        defs=[]
        for c in (c1,c0):
            on=[arms[s,c,g]["stations"][j] for g in GRIDS]
            need(all(abs(a["a"]/b["a"]-1)<=2e-14 for a,b in zip(on,off,strict=True)),
                 "pair alignment")
            defs.append(interval([a[obs]-b[obs] for a,b in zip(on,off,strict=True)],off[-1][obs]))
        v,lo,hi=divide(*defs)
        key=s,obs,f"{c1}/{c0}",j
        recorded=archived[key]
        need(recorded["post"]=="True" and recorded["status"]=="below" and
             0<lo<=hi<c1/c0 and
             all(math.isclose(float(recorded[k]),x,rel_tol=2e-15) for k,x in
                 zip(("ratio","lo","hi"),(v,lo,hi),strict=True)), "ratio interval")
        count+=1
        if s==100 and (c1,c0)==(2,.5) and j==40:
            final[obs]=[v,lo,hi]
    ppm={}
    for share in SHARES:
        on=arms[share,1,3]["stations"][-1]
        off=arms[share,None,3]["stations"][-1]
        ppm[str(share)]={key:(on[key]-off[key])/off[key]*1e6 for key in ("H","phi")}
    last=[a["last"] for a in arms.values()]
    return dict(on1_clock1_100_at_1p11_ppm=anchors, on1_births=prior_births,
                histories=len(arms),births=births,
                post_join_stations=len(post),sublinear_intervals=count,final_A=1.2,
                final_clock1_ppm=ppm,
                final_J_min=min(a["J"] for a in last),final_u=[min(a["u"] for a in last),
                max(a["u"] for a in last)],finest_peak_energy=peak,final_100_ratio_2_over_0p5=final)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("on1")
    p.add_argument("join1_qualification")
    p.add_argument("continuation")
    a=p.parse_args()
    try:
        paths=(a.on1,a.join1_qualification,a.continuation)
        for path,digest in zip(paths,ARCHIVES,strict=True):
            pin(path,digest)
        with zipfile.ZipFile(paths[0]) as on, zipfile.ZipFile(paths[1]) as qual, zipfile.ZipFile(paths[2]) as con:
            result=verify(on,qual,con)
        need(result==json.loads((HERE/"reference.json").read_text()),"compact reference")
    except (ValueError,KeyError,OSError,zipfile.BadZipFile) as exc:
        p.exit(2,f"{exc}\n")
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()

"""Retained-record arithmetic for the frozen N=8 instantaneous-rate ledger."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from pathlib import Path
import json
import math
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"n8-clock-review"))
from compare_saved_rates import (
    NATIVE, PROD, NATIVE_SHA, PROD_SHA, NP, PP, binary64, digest,
    parse_matrix, verified, dot,
)

SCALARS=("S","PS","D","PD","phi","Pi")
U=Q(1,2**53)
REFERENCE_PAD=Q("1e-69")
NATIVE_KAPPA=Q(8*3.141592653589793)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def matvec(matrix, vector):
    return [dot(row,vector) for row in matrix]


def norm(vector):
    return max(map(abs,vector))


def gamma(n):
    return n*U/(1-n*U)


def oracle():
    with localcontext() as ctx:
        ctx.prec=90
        kappa=8*D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
        s, ps, d, pd, phi, pi=map(D,(".0001",".00002",".0008","-.00003",".1",".0003"))
        rho_d,rho_b,rho_r=map(D,(".003",".001",".001"))
        v0, beta, TODAY = map(D,("8.242522415500654e-5","-.04",".179055"))
        ed=(-2*beta*phi).exp()
        ed0=(-2*beta*TODAY).exp()
        lam=kappa/(D(".2")*v0)*(-4*beta*TODAY).exp()
        a=D(".93")/(1+3*ed0).sqrt()
        b=D(".07")/ed0.sqrt()
        beta_eff=beta*(3*a*ed/(1+3*ed).sqrt()+b*ed.sqrt())/(a*(1+3*ed).sqrt()+b*ed.sqrt())
        potential=s*s/2-ed*d*d/2+lam/8*(s**4+6*s*s*d*d+d**4)+v0*(-phi).exp()/kappa
        grad_s=s+lam/2*s**3+3*lam*s*d*d/2
        grad_d=-ed*d+lam/2*d**3+3*lam*d*s*s/2
        grad_phi=beta*ed*d*d-v0*(-phi).exp()/kappa
        kinetic=(ps*ps+pd*pd+pi*pi/kappa)/2
        rho=(rho_d+rho_b+rho_r)/kappa+kinetic+potential
        pressure=rho_r/(3*kappa)+kinetic-potential
        K=-(3*kappa*rho).sqrt()
        Kdot=3*kappa*(rho+pressure)/2
        rhodot=K*(rho+pressure)
        return {k:Q(v) for k,v in {
            "S":ps,"PS":K*ps-grad_s,"D":pd,"PD":K*pd-grad_d,"phi":pi,
            "Pi":K*pi-kappa*grad_phi+beta_eff*rho_d,
            "K":K,"Kdot":Kdot,"rho":rho,"pressure":pressure,"rho_dot":rhodot,
            "H_trace":4*K*Kdot/3,"H_density":-2*kappa*rhodot,
            "U_S":grad_s,"U_D":grad_d,"U_phi":grad_phi,
            "kappa":kappa,"dust_amp":rho_d,"baryon_amp":rho_b,"radiation_amp":rho_r,
            "extra_pi":beta_eff*rho_d,
        }.items()}


def read_capture(data,name,shape):
    raw=data[NP+"capture/"+name+".f64"]
    items=binary64(raw)
    if len(shape)==1:
        check(len(items)==shape[0],"wrong capture vector length")
        return items
    check(len(items)==shape[0]*shape[1],"wrong capture matrix length")
    return [items[i*shape[1]:(i+1)*shape[1]] for i in range(shape[0])]


def symmetric_upper(m):
    return [[m[min(i,j)][max(i,j)] for j in range(len(m))] for i in range(len(m))]


def p_derivative(values,weights,order):
    """Inner even-parity path, with archived outer weight error enclosures."""
    h=Q(1,8)
    af=list(map(float,values))
    extended=af[1::-1]+af
    out=[]
    for i in range(8):
        if i<6:
            a,b,c,d,e=extended[i:i+5]
            if order==1:
                value=(a-8*b+8*d-e)/(12*.125)
            else:
                value=(-a+16*b-30*c+16*d-e)/(12*.125**2)
            out.append((Q(value),Q(0)))
        else:
            vector=[Q(float.fromhex(t)) for t in weights[f"{i}:{order}"]["weights"]]
            products=[x*y for x,y in zip(vector,values[3:],strict=True)]
            total=sum(products)/h**order
            error=gamma(5)*sum(map(abs,products))/h**order
            out.append((total,error))
    return out


def scalar_native(n,maps,q,anchor,oracle_values,weights):
    M,L,T,F,G=[parse_matrix(maps[k]) for k in ("M","L","T","F","L_mass_inverse")]
    lapse=matvec(F,q)
    target_load=matvec(T,q)
    projection=[x-y for x,y in zip(matvec(G,target_load),lapse,strict=True)]
    check(dot(weights,projection)==0,"global projection does not cancel")
    result={}
    for i,name in enumerate(SCALARS):
        role="field" if i%2==0 else "momentum"
        col=i//2
        Uw=symmetric_upper(read_capture(n,role+".M",(8,8)))
        bb=[row[col] for row in read_capture(n,role+".load",(8,3))]
        xx=[row[col] for row in read_capture(n,role+".result",(8,3))]
        s=oracle_values[name]
        r_form=norm([b-s*t for b,t in zip(bb,target_load,strict=True)])
        r_matrix=norm([a-b for a,b in zip(matvec(Uw,xx),matvec(M,xx),strict=True)])
        r_solve=norm([a-b for a,b in zip(bb,matvec(Uw,xx),strict=True)])
        defect=r_form+r_matrix+r_solve+REFERENCE_PAD*norm(target_load)
        vals=[v/anchor for v in matvec(L,xx)]
        targets=[s*a/anchor for a in lapse]
        bounds=[(defect*sum(map(abs,row))+abs(s*p)+REFERENCE_PAD*a)/anchor
                for row,p,a in zip(G,projection,lapse,strict=True)]
        errors=[v-e for v,e in zip(vals,targets,strict=True)]
        check(all(abs(e)<=b for e,b in zip(errors,bounds,strict=True)),"Native independent scalar bound")
        gv,gt=dot(weights,vals),dot(weights,targets)
        gb=(24*defect+REFERENCE_PAD*dot(weights,lapse))/anchor
        check(abs(gv-gt)<=gb,"Native global scalar bound")
        result[name]={"values":vals,"errors":errors,"bounds":bounds,"global":gv,
                      "global_error":gv-gt,"global_bound":gb,
                      "load_defect":r_form,"matrix_action_error":r_matrix,"solve_residual":r_solve}
    return result


def plate(x):
    if isinstance(x,Q):
        return {"exact":str(x),"approx":float(x)}
    if isinstance(x,dict):
        return {k:plate(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):
        return [plate(v) for v in x]
    return x


def main():
    n,p=verified(NATIVE,NATIVE_SHA),verified(PROD,PROD_SHA)
    nr=json.loads(n[NP+"guarded/initial.json"])
    nb=json.loads(n[NP+"guarded/binding.json"])
    pi=json.loads(p[PP+"inputs.json"])
    pr=json.loads(p[PP+"rates.json"])
    ns=json.loads(n[NP+"scope.json"])
    check(nr["status"]=="valid" and nb["record_sha256"]==digest(n[NP+"guarded/initial.json"])
          and nb["half_tick"]==0 and ns["temporal_steps"]==0 and pr["temporal_steps"]==0
          and pr["input_sha256"]==digest(p[PP+"inputs.json"]),"invalid saved inputs")
    maps=json.loads(n["reference/native-exact-maps.json"])
    v=[Q(row[0]) for row in maps["volume"]]
    w=[3*x for x in v]
    q=[Q(a) for a in nr["rate"]["solved_lapse"][:-1]]
    check(q==binary64(n[NP+"capture/source.q.f64"]),"Native solved lapse join")
    n_anchor=dot(q[:4],[Q(27,32),Q(9,64),Q(5,32),Q(-3,64)])
    n_lapse=[x/n_anchor for x in matvec(parse_matrix(maps["F"]),q)]
    geometry=pi["stage_geometry"]
    pa=[Q(a) for a in geometry["alpha"]]
    p_anchor=pa[0]
    p_lapse=[a/p_anchor for a in pa]
    check(all(geometry[k]==[1.0]*8 for k in ("a","b","X")) and geometry["beta"]==[0.0]*8,
          "production flat slice mismatch")
    o=oracle()
    check(abs(o["H_trace"]+o["H_density"])<REFERENCE_PAD,"analytic homogeneous flat H identity")

    native_scalar=scalar_native(n,maps,q,n_anchor,o,w)
    scalar={}
    for name in SCALARS:
        vals=[Q(x)/p_anchor for x in pr["scalars"][name]]
        err=[x-a*o[name] for x,a in zip(vals,p_lapse,strict=True)]
        xi=native_scalar[name]
        gap=[x-y for x,y in zip(xi["values"],vals,strict=True)]
        row={"native":xi,"production":{"values":vals,"errors":err,"global":dot(w,vals),
                  "global_error":dot(w,err)},"same_clock_gap":gap,
             "same_clock_global_gap":dot(w,gap)}
        if name in ("S","D","phi"):
            momentum={"S":"PS","D":"PD","phi":"Pi"}[name]
            bounds=[a*(abs(Q(x)-o[name])+U*abs(Q(x))+REFERENCE_PAD) for a,x in
                    zip(p_lapse,pi["scalars"][momentum],strict=True)]
            check(all(abs(e)<=b for e,b in zip(err,bounds,strict=True)),"production field multiplication bound")
            row["production"]["bounds"]=bounds
        scalar[name]=row

    g=pr["geometry_split"]
    trace_l2=[Q(x)/p_anchor for x in g["primary_l2"]["K"]]
    trace_l3=[Q(x)/p_anchor for x in g["primary_l3"]["K"]]
    p_K=[a+b for a,b in zip(trace_l2,trace_l3,strict=True)]
    n_K=Q(nr["rate"]["geometry_rates"]["K"])/n_anchor
    weights=json.loads(p["i5-evidence/production-stencil-conditions.json"])["weights"]
    a1,a2=[p_derivative(pa,weights,m) for m in (1,2)]
    met=[Q(1)]*8
    metric_d1=p_derivative(met,weights,1)
    lap_rows=[]
    for i,r in enumerate(pi["radius"]):
        # a=b=X=1 makes the metric-gradient combination
        # 0.5*a'-b'-2*chip identically 0.5*D1(1).
        d1,e1=a1[i]
        d2,e2=a2[i]
        md,me=metric_d1[i]
        factor=2/Q(r)-md/2
        expected=-(d2+d1*factor)
        error=e2+e1*abs(factor)+(abs(d1)+e1)*me/2+gamma(12)*(
                    abs(d2)+e2+(abs(d1)+e1)*(abs(factor)+me/2))
        measured=Q(g["primary_l2"]["K"][i])
        check(abs(measured-expected)<=error,"production saved K L2 stencil")
        lap_rows.append({"measured":measured/p_anchor,"decoded":expected/p_anchor,
                         "radius":error/p_anchor})

    # At inner cells the archived stencil has the literal ordered arithmetic
    # given by p_derivative(). Subtract that evaluated spatial term only in
    # this ledger. Boundary dot-products retain an interval, so they stay out
    # of this more precise diagnostic.
    for name, field in (("PS","S"),("PD","D"),("Pi","phi")):
        values=[Q(f) for f in pi["scalars"][field]]
        df1,df2=[p_derivative(values,weights,m) for m in (1,2)]
        nonspatial=[]
        for i in range(6):
            r=Q(pi["radius"][i])
            fp,fpp=df1[i][0],df2[i][0]
            spatial=(pa[i]*(fpp-fp*(metric_d1[i][0]/2-2/r))+a1[i][0]*fp)/p_anchor
            nonspatial.append(scalar[name]["production"]["errors"][i]-spatial)
        scalar[name]["production"]["inner_residual_after_saved_stencil_term"]=nonspatial
        print(name,"production inner remainder after saved spatial term",float(norm(nonspatial)))

    prod_logj=[(Q(a)/2+Q(b)-3*Q(x))/p_anchor for a,b,x in
               zip(g["explicit"]["a"],g["explicit"]["b"],g["explicit"]["X"],strict=True)]
    geom=nr["rate"]["geometry_rates"]
    n_logj0=3*Q(geom["L0"])/n_anchor
    check(not any(geom["k"]) and not any(geom["ell"][7:]),
          "retained Native volume variation reaches annular shells")

    # Linearized density chain rule on the ideal homogeneous rest fixture.
    # Keep this proxy distinct from differentiating the full curvature and
    # discrete gradient stress of a candidate trajectory.
    def h_row(vol_rate,Kdot,startK,capped_energy,rates,lapse):
        fluid_rate=(sum(capped_energy)-(o["dust_amp"]+o["baryon_amp"]+o["radiation_amp"])*vol_rate)/o["kappa"]
        sf=o["U_S"]*rates["S"]+Q(".00002")*rates["PS"]
        df=o["U_D"]*rates["D"]+Q("-.00003")*rates["PD"]
        pf=o["U_phi"]*rates["phi"]+Q(".0003")/o["kappa"]*rates["Pi"]
        rho_rate=fluid_rate+sf+df+pf
        k_term=4*startK*Kdot/3
        rho_term=-2*o["kappa"]*rho_rate
        return {"rho_dot":rho_rate,"rho_oracle":lapse*o["rho_dot"],"K_term":k_term,
                "rho_term":rho_term,"flat_tangent":k_term+rho_term,
                "fluid":fluid_rate,"S_scalar":sf,"D_scalar":df,"phi_scalar":pf}
    h_p=[h_row(prod_logj[i],p_K[i],Q(geometry["K"][i]),
               [Q(pr["matter"][name]["energy_t"][i])/(Q(pi["radius"][i])**2*p_anchor)
                for name in ("dark_matter","baryons","radiation")],
               {k:scalar[k]["production"]["values"][i] for k in SCALARS},p_lapse[i])
         for i in range(8)]
    h_n=[None]+[h_row(n_logj0,n_K,Q(nr["state"][0]["K"]),
               [Q(nr["rate"]["matter_rates"][name][1][i])/(8*v[i]*n_anchor)
                for name in ("dark_matter","baryons","radiation")],
               {k:scalar[k]["native"]["values"][i] for k in SCALARS},n_lapse[i])
         for i in range(1,8)]
    species={}
    for native_name, oracle_amp in (("dark_matter","dust_amp"),("baryons","baryon_amp"),
                                   ("radiation","radiation_amp")):
        nrows=nr["rate"]["matter_rates"][native_name]
        psource=pr["matter"][native_name]
        for name,n_values,p_values in (("rest",nrows[0],psource["rest"]),
                                      ("energy",nrows[1],psource["energy_t"])):
            nn=[Q(x)/(8*vol*NATIVE_KAPPA*n_anchor) for x,vol in zip(n_values,v,strict=True)]
            pp=[Q(x)/(Q(radius)**2*o["kappa"]*p_anchor) for x,radius in
                zip(p_values,pi["radius"],strict=True)]
            gap=[a-b for a,b in zip(nn,pp,strict=True)]
            if native_name=="dark_matter":
                q_star=-o["extra_pi"]*Q(".0003")/o["kappa"]
            elif native_name=="radiation" and name=="energy":
                q_star=o["K"]*o[oracle_amp]/(3*o["kappa"])
            else:
                q_star=Q(0)
                check(all(x==0 for x in n_values+p_values),"per-cell source-zero check")
            species[native_name+"_"+name]={
                "native":nn,"production":pp,"centre_gap":gap[0],"domain_gap":dot(w,gap),
                "reference_proper_rate":q_star,
                "native_max_error":norm([a-b*q_star for a,b in zip(nn,n_lapse,strict=True)]),
                "production_max_error":norm([a-b*q_star for a,b in zip(pp,p_lapse,strict=True)]),
            }
    rest=species["dark_matter_rest"]
    energy=species["dark_matter_energy"]
    check(rest["native"]==energy["native"] and all(a>0 for a in rest["production"]),
          "distinct nonzero rest-current check")
    zero_control=[Q(0)]*8
    zero_control[0]=Q(1)
    zero_control[1]=-w[0]/w[1]
    check(dot(w,zero_control)==0 and any(zero_control),"zero rows should distinguish a compensated mutation")
    rest_energy_delta=norm([a-b for a,b in zip(rest["production"],energy["production"],strict=True)])
    print("production DM rest vs energy max",float(rest_energy_delta))
    print("radiation energy ledger", {key:float(value) for key,value in
          species["radiation_energy"].items() if isinstance(value,Q)})

    # Metric-only conformal curvature scale check at the centre. Use the
    # exact even stencil on the saved X direction, in the anchored clock.
    check(not any(g["explicit"]["a"]) and not any(g["explicit"]["b"]),
          "scalar curvature scale check requires a conformal direction")
    xdot=[Q(x)/p_anchor for x in g["explicit"]["X"]]
    xhead=xdot[1::-1]+xdot[:3]
    exact_dx=dot([Q(1),Q(-8),Q(0),Q(8),Q(-1)],xhead)/(12*Q(1,8))
    exact_d2x=dot([Q(-1),Q(16),Q(-30),Q(16),Q(-1)],xhead)/(12*Q(1,64))
    metric_curvature_scale=4*(exact_d2x+2*exact_dx/Q(pi["radius"][0]))
    print("production centre metric curvature direction scale",float(metric_curvature_scale))

    output={"oracle":o,"scalar":scalar,"species":species,
            "trace":{"native":n_K,"native_K_report":Q(nr["rate"]["K_rate"])/n_anchor,"p_total":p_K,"p_L2":trace_l2,
                     "p_L3":trace_l3,"p_projected":Q(pr["cmc_projected_kdot"])/p_anchor,
                     "n_oracle":[o["Kdot"]*a for a in n_lapse],"p_oracle":[o["Kdot"]*a for a in p_lapse],
                     "production_L2_replication":lap_rows},
            "volume":{"production_logj":prod_logj,"native_logj_origin_and_annular":n_logj0,
                      "native_centre_shell":"unscored volume-map term"},
            "flat_proxy":{"production":h_p,"native":h_n,
                          "production_centre_metric_curvature_scale":metric_curvature_scale}}
    (HERE/"instantaneous-rate-ledger.json").write_text(json.dumps(plate(output),indent=2)+"\n")
    for name,row in scalar.items():
        print(name,f'oracle {float(o[name]):+.13e}',
              f'Native max error {float(norm(row["native"]["errors"])):.5e}, max certificate {float(max(row["native"]["bounds"])):.5e}',
              f'production max deviation {float(norm(row["production"]["errors"])):.5e}',
              f'global gap {float(row["same_clock_global_gap"]):+.5e}')
    print("K oracle, Native, production CMC projection",*[float(x) for x in
              (o["Kdot"],n_K,output["trace"]["p_projected"])])
    print("production K total max residual",float(norm([x-a*o["Kdot"] for x,a in zip(p_K,p_lapse,strict=True)])))
    print("production K L3 max residual",float(norm([x-a*o["Kdot"] for x,a in zip(trace_l3,p_lapse,strict=True)])))
    print("production centre K L2",float(trace_l2[0]),"target",lap_rows[0])
    print("production flat tangents",[float(row["flat_tangent"]) for row in h_p])
    print("native flat tangents",[float(row["flat_tangent"]) if row else None for row in h_n])


if __name__=="__main__":
    main()

"""Compare the two archived N=8 readbacks using rational arithmetic only."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import inf, nextafter
from pathlib import Path
import struct
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent
NATIVE = ROOT / "N8-Native-zero-step-evidence.zip"
PROD = ROOT / "N8-production-stage0-evidence.zip"
NP = "live-retry/"
PP = "i5-evidence/production-stage0-retry/"
NATIVE_SHA = "ff61382d94e75b53678b7a88db0366bd0d6746f15fc7d12e74c02de4f6dfc7cf"
PROD_SHA = "cff510377c44247eb6050d8c144fdba2abff892cf6ccffd305abb128f9d80177"
PROD_KAPPA = 8*Q("3.141592653589793238462643383279502884197169399375105820974944592")
NATIVE_KAPPA = Q(8*3.141592653589793)
SCALAR_C = Q(float.fromhex("0x1.050552c784a42p-3"))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def verified(archive, expected):
    check(digest(archive.read_bytes()) == expected, "source ZIP SHA-256 changed")
    with ZipFile(archive) as z:
        check(z.testzip() is None and len(set(z.namelist())) == len(z.namelist()), "ZIP integrity failed")
        manifest = json.loads(z.read("SHA256SUMS.json"))
        check(set(z.namelist()) == set(manifest) | {"SHA256SUMS.json"}, "archive membership differs")
        data = {name: z.read(name) for name in manifest}
        check(all(digest(data[name]) == sha for name, sha in manifest.items()), "member digest mismatch")
    return data


def dot(a, b):
    return sum((x*y for x,y in zip(a,b,strict=True)), Q(0))


def parse_matrix(rows):
    return [[Q(s) for s in row] for row in rows]


def binary64(data):
    return [Q(v[0]) for v in struct.iter_unpack("<d",data)]


def upper(value):
    return Q(nextafter(float(value), inf))


def scalar_decimal(value):
    return {"exact_fraction": str(value), "approx":float(value)}


def interval_error(value, bounds):
    return max(abs(value-b) for b in bounds)


def overlap(a, b):
    return max(a[0],b[0]) <= min(a[1],b[1])


def row_record(native, production, n_radius, p_radius, nt, pt):
    delta = native-production
    target_delta = tuple(x-pt for x in nt)
    discrepancy = interval_error(delta,target_delta)
    check(discrepancy <= n_radius+p_radius, "same-clock target-adjusted discrepancy outside budget")
    check(overlap((native-n_radius,native+n_radius),(production-p_radius,production+p_radius)),
          "same-clock raw intervals disjoint")
    return {key:scalar_decimal(value) for key,value in {
        "Native":native, "Production":production, "Native_minus_Production":delta,
        "Native_bound":n_radius,"Production_bound":p_radius,
        "combined_bound":n_radius+p_radius,
        "target_offset_lower":target_delta[0],"target_offset_upper":target_delta[1],
        "target_adjusted_abs_upper":discrepancy,
    }.items()}


def main():
    n,p = verified(NATIVE,NATIVE_SHA),verified(PROD,PROD_SHA)
    n_guard = json.loads(n[NP+"guarded/initial.json"])
    n_binding = json.loads(n[NP+"guarded/binding.json"])
    n_score = json.loads(n[NP+"native-signed-score.json"])
    capture = json.loads(n[NP+"capture/manifest.json"])
    p_input = json.loads(p[PP+"inputs.json"])
    p_rates = json.loads(p[PP+"rates.json"])
    p_score = json.loads(p[PP+"production-signed-score.json"])
    check(n_guard["status"] == n_binding["status"] == "valid" and n_score["status"] == "scored"
          and capture["public_binding"] and capture["public_record_sha256"] == n_binding["record_sha256"]
          == digest(n[NP+"guarded/initial.json"]), "Native score not bound to valid zero-step record")
    check(p_rates["input_sha256"] == digest(p[PP+"inputs.json"])
          and p_rates["temporal_steps"] == 0 and all(s["dm_pass"] and s["scalar_pass"] for s in p_score),
          "production output not bound to scored zero-step record")
    check(n_binding["half_tick"] == 0 and n_binding["resolution"] == 8
          and n_binding["radius"] == 1 and p_input["time"] == 0
          and n_guard["reference"][7:13] == [p_input["scalars"][name][0] for name in ("S","PS","D","PD","phi","Pi")],
          "different initial fixtures")
    check(p_input["stage_geometry"]["beta"] == [0.0]*8 and p_input["radius"]==[(2*i+1)/16 for i in range(8)],
          "unexpected production clock/mesh inputs")

    q = binary64(n[NP+"capture/source.q.f64"])
    check(q == [Q(v) for v in n_guard["rate"]["solved_lapse"][:-1]],"wrong Native lapse")
    # Both adjacent Hermite derivative scales equal the width of the first
    # y-cell. At r*=1/16, y=r^2 is one quarter of that cell.
    n_anchor = dot(q[:4], [Q(27,32), Q(9,64), Q(5,32), Q(-3,64)])
    pa = [Q(a) for a in p_input["stage_geometry"]["alpha"]]
    p_anchor = pa[0]
    check(n_anchor>0 and all(a>0 for a in pa),"non-positive stored clock")
    p_ratio = [a/p_anchor for a in pa]

    maps=json.loads(n["reference/native-exact-maps.json"])
    volumes=[Q(row[0]) for row in maps["volume"]]
    physical_w=[3*v for v in volumes]
    check(physical_w==[Q((i+1)**3-i**3,512) for i in range(8)],"shell weights differ")
    n_ratios=[dot(row,q)/n_anchor for row in parse_matrix(maps["F"])]

    q_interval_record=json.loads(n["reference/i5_exchange_reference_certificate.json"])["intervals"]["Q_dec_scalar"]
    q_interval=tuple(Q(q_interval_record[key+"_decimal_outward"]) for key in ("lower","upper"))
    p_ref={k:Q(p_score[0][k+"_target"]) for k in ("scalar","dm")}
    check(q_interval[0]<=p_ref["scalar"]<=q_interval[1] and p_ref["dm"] == -p_ref["scalar"],
          "independent targets disagree")

    fields=[Q(row[2]) for row in n_guard["rate"]["weak"]["scalar_rates"][4:6]]
    check(len(fields)==2,"missing scalar channels")
    f,mom=[[Q(v) for v in row] for row in n_guard["rate"]["weak"]["scalar_rates"][4:6]]
    scalar_coeff=[Q(.0003)/NATIVE_KAPPA*(a-SCALAR_C*b) for a,b in zip(mom,f,strict=True)]
    n_raw={
        "scalar":[dot(row,scalar_coeff) for row in parse_matrix(maps["L"])],
        "dm":[Q(a)/(8*v*NATIVE_KAPPA) for a,v in
              zip(n_guard["rate"]["matter_rates"]["dark_matter"][1],volumes,strict=True)],
    }
    p_raw={
        "scalar":[(Q(a)-SCALAR_C*Q(b))*Q(".0003")/(PROD_KAPPA*alpha) for a,b,alpha in
                  zip(p_rates["scalars"]["Pi"],p_rates["scalars"]["phi"],pa,strict=True)],
        "dm":[Q(a)/(Q(r)**2*PROD_KAPPA*alpha) for a,r,alpha in
              zip(p_rates["matter"]["dark_matter"]["energy_t"],p_input["radius"],pa,strict=True)],
    }
    result={
        "clock":"proper time of the normal at r=1/16",
        "native_lapse_anchor":scalar_decimal(n_anchor),
        "production_lapse_anchor":scalar_decimal(p_anchor),
        "native_minus_one":scalar_decimal(n_anchor-1),
        "production_minus_one":scalar_decimal(p_anchor-1),
        "native_domain_lapse_ratio":scalar_decimal(dot(physical_w,n_ratios)),
        "production_domain_lapse_ratio":scalar_decimal(dot(physical_w,p_ratio)),
        "native_domain_lapse_ratio_minus_one":scalar_decimal(dot(physical_w,n_ratios)-1),
        "production_domain_lapse_ratio_minus_one":scalar_decimal(dot(physical_w,p_ratio)-1),
        "archives":{"Native":NATIVE_SHA,"Production":PROD_SHA},
        "channels":{},
    }
    for name in ("scalar","dm"):
        score=n_score["channels"]["scalar" if name=="scalar" else "dark_matter"]
        prod_per_row=[Q(row[name+"_budget"]) for row in p_score]
        check(all(float(x) == y["value"] for x,y in zip(n_raw[name],score["shells"],strict=True))
              and float(dot(physical_w,n_raw[name])) == score["global"]["value"],
              "Native observable does not reproduce the saved score")
        check(all(abs(x-Q(y[name])) < Q("1e-87")
                  for x,y in zip(p_raw[name],p_score,strict=True)),
              "production observable does not reproduce the saved score")
        nat=[x/n_anchor for x in n_raw[name]]
        pr=[x*r for x,r in zip(p_raw[name],p_ratio,strict=True)]
        bn=[upper(row["bound"])/n_anchor for row in score["shells"]]
        bp=[x*r for x,r in zip(prod_per_row,p_ratio,strict=True)]
        oracle=q_interval if name=="scalar" else tuple(-x for x in reversed(q_interval))
        n_targets=[tuple(x*r for x in oracle) for r in n_ratios]
        p_targets=[p_ref[name]*x for x in p_ratio]
        rows=[row_record(*values) for values in zip(nat,pr,bn,bp,n_targets,p_targets,strict=True)]
        ng_target=tuple(dot(physical_w,[interval[i] for interval in n_targets]) for i in (0,1))
        glob=row_record(dot(physical_w,nat),dot(physical_w,pr),upper(score["global"]["bound"])/n_anchor,
                        dot(physical_w,bp),ng_target,dot(physical_w,p_targets))
        result["channels"][name]={"shells":rows,"domain":glob}
    (OUT/"same-clock-comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    for key in ("native_minus_one","production_minus_one","native_domain_lapse_ratio_minus_one",
                "production_domain_lapse_ratio_minus_one"):
        print(key,f"{result[key]['approx']:+.16e}")
    for name,c in result["channels"].items():
        print(name)
        for label,row in [("centre",c["shells"][0]),("domain",c["domain"])]:
            print(label," ".join(f"{k}={v['approx']:+.17e}" for k,v in row.items()))
        print("largest abs gap",max(abs(r["Native_minus_Production"]["approx"]) for r in c["shells"]))
        print("largest adjusted", max(r["target_adjusted_abs_upper"]["approx"] for r in c["shells"]))


if __name__=="__main__":
    main()

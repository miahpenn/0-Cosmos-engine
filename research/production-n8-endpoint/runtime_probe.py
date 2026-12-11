"""Exact archived runtime probe extracted from an immutable launcher, no engine import."""
import ast,ctypes,hashlib,importlib.util,io,json,math,os,platform,struct,sys,zipfile
from pathlib import Path
PACK_SHA="7eacfb2a59da6dc749ded82041731abd3292f4c66738f1957e1f255e8c752d22"
LAUNCHER_SHA="9bfb5bc42fa162435a70b723fc08f043bad4bc165ee041313ede033f7cef754e"
ATTEST_SHA="2a96102c040f4d2ac53dbd9042980ce0cd9e7e8916d33ed7bbaf8a41ac2620c2"
MIXED_SHA="913272e2f4ec4558358603c31c658744f95e7bb83d7ed750ee5c807788cff790"
INSPECTOR_SHA="eb83e79b200734ce2a573a5dd8a6f4beead76ff54e4e73278bb102d3c76fdc45"
ROOT="sd-g2-final-mixed-launch-c792c384/"
def sha(b): return hashlib.sha256(b).hexdigest()
def check(ok,msg):
    if not ok: raise ValueError(msg)
def probe(packet,site,out):
    report={"status":"stopped","engine_imports":0,"wall_calls":0,"packet_sha256":PACK_SHA}
    try:
        b=Path(packet).read_bytes()
        check(sha(b)==PACK_SHA,"packet bytes")
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            m=json.loads(z.read("ENDPOINT-MANIFEST.json"))["sha256"]
            check(len(m)==127 and len(z.namelist())==128 and set(z.namelist())==set(m)|{"ENDPOINT-MANIFEST.json"},"packet roster")
            check(all(sha(z.read(k))==v for k,v in m.items()),"packet member")
            def selected(name,digest):
                b=z.read(ROOT+name);check(sha(b)==digest,name);return b
            launcher=selected("run_endpoint_wall_held.py",LAUNCHER_SHA)
            inspector=selected("runtime_inspector.py",INSPECTOR_SHA)
            expected=json.loads(selected("pins/production-runtime-attestation.json",ATTEST_SHA))["runtime"]
            mixed=json.loads(selected("live-full-metric-r2/preflight.json",MIXED_SHA))["runtime"]
            pin=json.loads(z.read(ROOT+"pins/launch-pins.json"))["arms"]["production"]
        check(sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode,"startup flags")
        check(sha(Path("/proc/self/exe").read_bytes())==pin["runtime"]["python_executable_sha256"],"interpreter bytes")
        check(not any(k in os.environ for k in ("LD_PRELOAD","LD_LIBRARY_PATH","PYTHONPATH","PYTHONHOME")),"injected startup environment")
        target=expected["profile"]
        for k,v in target["environment"].items(): check(os.environ.get(k)==v,"environment "+k)
        check(platform.platform()==target["platform"],"platform "+platform.platform())
        sys.path.append(str(Path(site).resolve(strict=True)))
        from types import ModuleType
        ins=ModuleType("pinned_runtime_inspector")
        exec(compile(inspector,"<pinned runtime inspector>","exec"),ins.__dict__)
        ins.EXPECTED_VERSIONS=dict(ins.EXPECTED_VERSIONS,python=pin["runtime"]["python"])
        # Compile just the exact nested attestation function. Never execute the launcher module.
        matches=[n for n in ast.walk(ast.parse(launcher)) if isinstance(n,ast.FunctionDef) and n.name=="runtime"]
        check(len(matches)==1,"runtime function roster")
        space=dict(globals(),ins=ins,site=Path(site).resolve(),pin=pin,target=target,expected=expected,arm="production")
        exec(compile(ast.Module(body=matches,type_ignores=[]),"<pinned runtime function>","exec"),space)
        observed=space["runtime"]()
        check(observed==mixed,"canonical full runtime report or path mismatch")
        check(not any(k=="engine" or k.startswith("engine.") for k in sys.modules),"engine imported")
        report.update(status="exact_runtime_only",runtime_report_sha256=sha(json.dumps(observed,sort_keys=True,separators=(",",":")).encode()))
    except Exception as e:
        report["reason"]=str(e)
    Path(out).write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    return 0 if report["status"]=="exact_runtime_only" else 2
if __name__=="__main__":
    raise SystemExit(probe(*sys.argv[1:]))

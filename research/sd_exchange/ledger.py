"""Patch A. Homogeneous frozen fixtures only. All powers in scalar stress units."""
import itertools, json, math, sys
from types import SimpleNamespace
import numpy as np
from pinned import PIN, load_sources, pins

K = 8*math.pi
B = -.04
V = 8.242522415500654e-5
L = K*math.exp(-4*B*.179055)/(.2*V)
groups = dict(R_SD=('S','D','store'), R_Dphi=('mass','reaction'), R_mphi=('dust','pull'))

def oracle(s,d,f,p,q,t,a,rho):
    # Independent complex-step differentiation, including variable mass.
    u = lambda x: np.exp(-2*B*x)
    mix = lambda x,y: L*6*x*x*y*y/8
    mass = lambda x: -u(x)*d*d/2
    floor = lambda x: -u(x)**2/(2*L)
    W = lambda x: (.93*np.sqrt((1+3*u(x))/(1+3*u(.179055)))
                   + .07*np.sqrt(u(x)/u(.179055)))
    grad = lambda fn,x: fn(x+1e-25j).imag/1e-25
    x = a*p*grad(lambda z:mix(z,d),s)
    y = a*q*grad(lambda z:mix(s,z),d)
    m = a*t*grad(mass,f)
    sea = a*t*grad(floor,f)
    dm = a*t*rho*grad(W,f)/W(f)/K
    e = ((p*p+q*q+s*s)/2 + mass(f) + L*(s**4+d**4)/8+mix(s,d)
         + (t*t/2+V*np.exp(-f))/K)
    return dict(S=-x,D=-y,store=x+y,mass=m,reaction=-m,sea=sea,
                excess=m-sea,dust=dm,pull=-dm,energy=e)

def read(pkg,s,d,f,p,q,t,a,rho):
    sc,ms = pkg.scalar_system,pkg.matter_system
    r = np.arange(8)+.5
    vec = lambda x: np.full(8,x,dtype=float)
    z,o = vec(0),vec(1)
    def spatial(x,parity):
        if not np.all(x==x[0]):
            raise ValueError('homogeneous fixtures only')
        return z
    grid = SimpleNamespace(centers=r,d1=spatial,d2=spatial)
    g = ms.BSSNMetricSlice(r,o,o,o,vec(a),z,z,z,z,z)
    fields = sc.ScalarFields(*map(vec,(s,p,d,q,f,t)))
    be = sc.dark_matter_coupling(fields.phi)
    def rhs(x,y,den=None):
        h = sc.ScalarFields(vec(x),vec(p),vec(y),vec(q),vec(f),vec(t))
        return sc.scalar_rhs_arrays(grid,g,h,beta_dm=be,rho_dm=den)
    full = rhs(s,d,vec(rho))
    bare = rhs(s,d)
    noD = rhs(s,0)
    noS = rhs(0,d)
    seaD = math.sqrt(2*math.exp(-2*B*f)/L)
    sea = rhs(0,seaD)
    md = ms.geometry_metric_derivatives(g,spatial)
    state = ms.initialize_dust(ms._metric_arrays(g),vec(rho))
    def dust(b):
        return pkg.matter_rhs.species_rhs(g,md,state,ms.Species.DARK_MATTER,
                                          full.phi,z,b).energy_t
    # Distinct measurements of the store and D mass from the scalar stress.
    def energy(x,y):
        h = sc.ScalarFields(vec(x),vec(p),vec(y),vec(q),vec(f),vec(t))
        return sc.scalar_projection(grid,g,h)[0]
    e = energy(s,d)
    mix = e-energy(0,d)-energy(s,0)+energy(0,0)
    store = 2*mix*(full.S/s+full.D/d) if s*d else z
    dmass = energy(0,d)-energy(0,0)-L*d**4/8
    m = -2*B*full.phi*dmass
    sea_work = -(sea.Pi-rhs(0,0).Pi)*t/K
    return dict(S=p*(full.PS-noD.PS),D=q*(full.PD-noS.PD),store=store,
                mass=m,reaction=(bare.Pi-noD.Pi)*t/K,sea=sea_work,
                excess=m-sea_work,dust=(dust(be)-dust(z))/(K*r**2),
                pull=(full.Pi-bare.Pi)*t/K,energy=e)

def judge(obs,ref):
    bad = []
    def check(k,v,scale):
        if np.shape(v)!=(8,) or not np.all(np.isfinite(v)) or not np.isfinite(scale) or np.any(abs(v)>2e-18+2e-12*scale):
            bad.append(k)
    for k,w in ref.items():
        check(k,obs[k]-w,abs(w))
    residuals = {}
    for k,legs in groups.items():
        residuals[k] = sum(obs[i] for i in legs)
        check(k,residuals[k],sum(abs(ref[i]) for i in legs))
    return bad,residuals

def main():
    pkg = load_sources()
    cases = []
    for scale,signs in itertools.product((.65,1.25),itertools.product((-1,1),repeat=3)):
        i,j,k = signs
        cases.append((.00082*scale,.00132*scale,scale-.8,.00031*i,
                      .00024*j,.007*k,scale,.00012*scale))
    cases += [(0.,.001,.2,.0002,.0003,0.,1.,.0001),
              (.001,0.,.2,.0002,.0003,0.,1.,.0001),
              (.001,.001,.2,0.,0.,0.,1.,.0001)]
    rows = []
    faults = {}
    for index,c in enumerate(cases):
        obs,ref = read(pkg,*c),oracle(*c)
        bad,res = judge(obs,ref)
        rows.append(dict(inputs=c,observed=obs,reference=ref,residuals=res,failures=bad))
        if index==0:
            for name,changes in dict(omit_S={'S':0},double_D={'D':2},double_store={'store':2},
                    omit_reaction={'reaction':0},reverse_dust={'dust':-1},
                    double_floor={'energy':1},balanced_m={'dust':2,'pull':2},
                    balanced_D={'mass':2,'reaction':2},balanced_SD={'S':2,'D':2,'store':2},
                    nonfinite={'pull':math.nan}).items():
                broken = dict(obs)
                for leg,factor in changes.items():
                    broken[leg] = obs[leg]*factor
                if name=='double_floor':
                    broken['energy'] = obs['energy']-math.exp(-4*B*c[2])/(2*L)
                failures,_ = judge(broken,ref)
                faults[name] = failures
                if not set(changes).issubset(failures):
                    raise RuntimeError('missed '+name)
    ok = all(not x['failures'] for x in rows)
    print(json.dumps(dict(pin=PIN,blobs=pins,python=sys.version,numpy=np.__version__,
         inputs='S D phi PS PD Pi lapse rho',passed=ok,faults=faults,rows=rows),
         default=lambda x:x.tolist(),allow_nan=False,indent=2))
    if not ok:
        raise SystemExit(1)

if __name__=='__main__':
    main()

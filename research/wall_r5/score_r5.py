"""Independent read-only replay of complete accepted prefixes; no solver calls.
External FRONTIER stdout is the trusted receipt binding. All rows re-read.
"""
import sys,json,hashlib,argparse
from pathlib import Path
import numpy as np
import card_r5 as C,wall_pins as P
from wall_r5 import compact_panels,flat_panels,observer,mesh,wall_record,W,OFF
from weak_reader import require,mx,rk4_balance,field_poly,COLLARS,WEIGHTS
from crossing import sha_array,clean
from raw_start import verify
from wall_runner import guard_packets,leg_eval
from wall_scorer import score_flux,score_profile,score_characteristic
from numpy.polynomial import Polynomial as Poly
from functools import lru_cache
@lru_cache(None)
def flat_operator(n):
    from wall_runner import ArmA
    from mesh import Mesh
    a=ArmA(n,Mesh);return a.A,a.K
def near(a,b,tol=1e-11):
    require(np.shape(a)==np.shape(b) and np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and mx(np.asarray(a)-b)<=tol,'operand discrepancy')
def equal(a,b):require(np.array_equal(a,b),'exact operand discrepancy')
def sub(d,p):return {k[len(p):]:d[k] for k in d.files if k.startswith(p)}
def project(x,F,Cm,n):
    y=x.copy();y[:n+2]-=F[1]@np.linalg.solve(Cm@F[1],Cm@y[:n+2]);return y
def ap_reconstruct(d,arm,n):
    z=d['z'];rhs=d['rhs'];m=mesh(n);r=P.R_AP
    i=int(m.panel(np.array([r]))[0]) if arm=='A' else int(d['ap_parent'])
    bounds=m.edge[i:i+2];p,g=m.basis(np.array([[r]]),np.array([i]));six=m.six[i];v=rhs[:n]
    ph=float(p[0,0]@z[:n][six]);sl=float(g[0,0]@z[:n][six]);ft=float(p[0,0]@v[six])
    if arm=='A':X=N=1.;B=0.
    else:
        near(d['ap_bounds'],bounds,1e-13)
        lo,hi=bounds;near(d['ap_x'],(lo+hi)/2+(hi-lo)/2*m.z,1e-13);near(d['ap_dr'],(hi-lo)/2*m.w,1e-13)
        def ev(k):return leg_eval(m,d['ap_'+k],r,lo,hi,nodes=d['ap_x'])
        X,N,B=map(ev,('X','N','B'));near(ev('ft'),ft,1e-12);near(ev('sl'),sl,1e-12)
    return dict(phi=ph,phi_r=sl,phi_t=ft,X=X,N=N,B=B,flux_density_flat=4*np.pi*r*r*(-ft*sl),phi_char_flux=-X*(ft-B*sl)*sl/N)
def inspect_row(d,row,arm,n,t):
    z=d['z'];rhs=d['rhs'];require(sha_array(z)==row['state_sha256'] and row['t']==t,'state/time identity')
    require(np.all(np.isfinite(z)) and np.all(np.isfinite(rhs)),'nonfinite row')
    ap=ap_reconstruct(d,arm,n)
    for k,v in ap.items():near(v,row['aperture'][k],1e-11)
    if arm=='A':
        equal(rhs[:n],z[n:]);M,Kflat=flat_operator(n)
        near(M@rhs[n:]+Kflat@z[:n],np.zeros(n),1e-10)
        pan=flat_panels(z);args=(0.,0.,0.,0.);Aw=0.
    else:
        require(float(d['state_sha256']==row['state_sha256'])==1.,'primitive state digest')
        guard_packets(z[-5:-3],-1,12/n,t,arm=arm)
        equal(rhs[-5:-3],d['rt']);near(rhs[-1],z[-1]*(float(d['K'])/3-float(d['Aw'])/2),1e-15)
        require(mx(d['res'])<=P.CAPS['solve_res'] and abs(mx(d['res'])-row['res'])<=1e-15,'stage solve residual binding')
        pan,err=compact_panels(d);args=[float(d[k]) for k in ('K','Kt','k','beta')];Aw=float(d['Aw'])
        if arm=='B':
            require(np.all(d['X']==1) and np.all(d['N']==1) and np.all(d['B']==0) and np.all(d['A']==0) and args[0]==args[1]==Aw==0,'nonflat B collar')
    rec=wall_record(pan,z,arm,args[0],Aw,args[2],args[3],ap)
    for k in ('p_r','W_w','m_MS','gauge'):near(rec[k],row[k],1e-12)
    for k,v in rec['wall_fields'].items():near(v,row['wall_fields'][k],1e-12)
    # Single GL24 replay of actual compact operands; original GL12/24 difference
    # is independently sampled with directed intervals below.
    from weak_reader import read
    reads={}
    for ell in COLLARS:
        for w in WEIGHTS:
            key=f'{ell}/{w}';a=read(pan,ell,w,*args,certify=False);b=row['reads'][key]
            short=read(pan,ell,w,*args,order=12,certify=False)
            gap=max(mx(np.array(a[k])-short[k]) for k in ('hcm','moment','conservative','measure_moment','measure_rhs'))
            require(gap<=C.GAUSS_CHECK and b['gauss12_24_gap']<=C.GAUSS_CHECK,'GL cross-reader discrepancy')
            near(gap,b['gauss12_24_gap'],1e-12)
            for k in ('hcm','moment','conservative','measure_moment','measure_rhs','max_internal_flux_jump','wall_flux','wall_scalar_flux'):
                near(a[k],b[k],1e-11)
            reads[key]=a
    rec['reads']=reads;rec['t']=t;rec['state_sha256']=sha_array(z);rec['args']=args
    return rec
def exact_sample(d,row,arm,n):
    # Interval on represented coefficients. Coupled path rebuilds exactly
    # from actual saved nodal primitive operands, not constraints. The scope
    # is this sample; no blanket continuum/all-stage enclosure claimed.
    from rational_panels import ExactPanel,interpolate,exact_integral,qpoly,field,aq,peval
    from interval_reader import enclosing_read
    from fractions import Fraction as Q
    m=mesh(n);z=d['z'];rhs=d['rhs']
    if arm=='A':
        pp=[]
        for p in flat_panels(z):
            r=qpoly([(aq(p.lo)+aq(p.hi))/2,(aq(p.hi)-aq(p.lo))/2]);Z=qpoly([0]);pp.append(ExactPanel(p.lo,p.hi,p.parent,qpoly([1]),qpoly([1]),Z,Z,(field(m,p.parent,r,z[:n]),Z,Z),(field(m,p.parent,r,z[n:]),Z,Z)))
        args=(0.,0.,0.,0.)
    else:
        fields=np.concatenate([z[:n][None],z[2*n+4:-5].reshape(2,2,n)[:,0]]);rates=np.concatenate([rhs[:n][None],rhs[2*n+4:-5].reshape(2,2,n)[:,0]])
        ends=list(map(aq,[z[-1]**-.5,1.,0.,d['FAw']]))
        pp=[]
        for i in reversed(range(len(d['parent']))):
            j=int(d['parent'][i]);lo,hi=m.edge[j:j+2];h=(aq(hi)-aq(lo))/2;r=qpoly([(aq(lo)+aq(hi))/2,h])
            g=[exact_integral(interpolate(m.z,d[key][i]),h,e) for key,e in zip(('sp','Np','shift_integrand','A_integrand'),ends)];ends=[peval(p,Q(-1)) for p in g]
            pp.append(ExactPanel(lo,hi,j,*g,tuple(field(m,j,r,a) for a in fields),tuple(field(m,j,r,a) for a in rates)))
        pp=pp[::-1];args=tuple(float(d[k]) for k in ('K','Kt','k','beta'))
    answer={}
    for ell in COLLARS:
        for w in WEIGHTS:
            key=f'{ell}/{w}';v=enclosing_read(pp,ell,w,*args)
            for k,intervals in v.items():
                for x,(lo,hi) in zip(row['reads'][key][k],intervals):require(lo-C.GAUSS_CHECK<=x<=hi+C.GAUSS_CHECK,'represented interval discrepancy')
            if arm=='Curved':
                for cap,(lo,hi) in zip(C.HCM_CAP,v['hcm']):require(max(abs(lo),abs(hi))<=cap,'represented interval HCM cap')
            answer[key]=v
    return answer
def score_arm(path,expected,arm,n,per):
    N,dt=P.step_rule(n,per);name=P.run_id(arm,n,per);paths=sorted(path.glob('*.npz'))
    require(paths,'no committed genesis')
    require(len(paths)<=N+1,'too many accepted steps')
    previous='GENESIS';F=None;Wsum=0.;m0=None;prev=None;lastz=None
    maxima={key:dict(rate=np.zeros(3),prefix=np.zeros(3),hcm=np.zeros(3),measure_rate=0.,measure_prefix=0.,jump=0.) for key in [f'{ell}/{w}' for ell in COLLARS for w in WEIGHTS]}
    prefix={k:np.zeros(3) for k in maxima};volume={k:0. for k in maxima};ledger=0.;flux_rows=[];char=[]
    samples=[];worst=-1;worst_sample=None
    for j,path0 in enumerate(paths):
        digest=hashlib.sha256(path0.read_bytes()).hexdigest();require(expected.get((name,j))==digest,'external frontier mismatch')
        require(path0.name==f'{j:06d}.npz','noncontiguous accepted prefix')
        with np.load(path0,allow_pickle=False) as d:
            m=json.loads(str(d['meta']))
            require((m['arm'],m['n'],m['per'],m['step'],m['run'],m['previous'],m['dt'],m['steps'])==(arm,n,per,j,name,previous,dt,N),'receipt identity')
            ed=sub(d,'e_');ep=inspect_row(ed,m['endpoint'],arm,n,j*dt)
            if j==0:
                raw=sub(d,'raw_')
                if arm=='A':
                    q,v=P.pulse_initial(mesh(n).c);equal(raw['q'],q);equal(raw['T'],v);equal(ed['z'],np.r_[q,v])
                else:
                    require(verify(raw)==m['raw_witness'],'raw preprojection witness')
                    near(raw['r'],C.PACKETS_R,1e-14);near(raw['p'],C.PACKETS_P,1e-14)
                    near(ed['z'][-5:-3],raw['r'],1e-14);near(ed['p'],raw['p'],1e-12)
                    near(ed['z'][2*n+4:-5].reshape(2,2,n)[:,0],raw['sd'],1e-13)
                    # Start xi projected from actual entering raw coefficients.
                    zz=raw['xi']-raw['Z'].T@np.linalg.solve(raw['Z']@raw['Z'].T,raw['Z']@raw['xi'])
                    near(ed['z'][:n+2],zz,1e-10)
                    mc=np.linalg.solve(ed['M'],ed['C'].T);F=(ed['C'],mc@np.linalg.inv(ed['C']@mc));near(F[0],ed['frame0']);near(F[1],ed['frame1']);proj=ed['projected'].copy();sl=slice(n+2,2*n+4);nu=-F[1].T@proj[sl];near(nu,ed['nu']);proj[sl]+=ed['C'].T@nu;proj[-3:-1]+=ed['Cr'].T@nu;near(proj,ed['z'])
                samples.append(('genesis',ed,m['endpoint']));m0=ep['m_MS']
            else:
                require(len(m['stages'])==4,'stage roster')
                ks=[];rows=[]
                for i,(off,w,r) in enumerate(zip(OFF,W,m['stages']),1):
                    s=sub(d,f's{i}_');a=inspect_row(s,r,arm,n,(j-1)*dt+off*dt)
                    require(r['ordinal']==i and r['weight']==w and r['dt']==dt and sha_array(s['trial'])==r['trial_state_sha256'],'stage binding')
                    trial=lastz if i==1 else lastz+dt*off*ks[-1];equal(s['trial'],trial)
                    if arm=='A':equal(s['z'],trial);equal(s['rhs'],s['chart'])
                    else:
                        near(s['z'],project(trial,F,s['C'],n),1e-11);near(s['C']@s['z'][:n+2],np.zeros(s['C'].shape[0]),1e-10)
                        k=s['rhs'].copy();sl=slice(n+2,2*n+4);lam=np.linalg.solve((s['C']@F[1]).T,F[1].T@k[sl])
                        k[sl]-=s['C'].T@lam;k[-3:-1]-=s['Cr'].T@lam;k[:n+2]-=F[1]@(F[0]@k[:n+2]);near(k,s['chart'],1e-11)
                    ks.append(s['chart']);rows.append(a)
                    flux_rows.append(dict(kind=1,weight=w,dt=dt,t_stage=r['t'],aperture=a['aperture']))
                    char.append((r['t'],a['aperture']['phi_char_flux']))
                    if abs(a['p_r'])>worst:worst=abs(a['p_r']);worst_sample=(f'stage-{j}-{i}',s,r)
                y=lastz+dt*sum(w*k for w,k in zip(W,ks));equal(ed['trial'],y)
                if arm=='A':equal(ed['z'],y)
                else:
                    near(ed['projected'],project(y,F,ed['C'],n),1e-11)
                    z=ed['projected'].copy();sl=slice(n+2,2*n+4);mc=np.linalg.solve(ed['M'],ed['C'].T);F=(ed['C'],mc@np.linalg.inv(ed['C']@mc))
                    near(F[0],ed['frame0']);near(F[1],ed['frame1']);nu=-F[1].T@z[sl];near(nu,ed['nu']);z[sl]+=ed['C'].T@nu;z[-3:-1]+=ed['Cr'].T@nu;near(z,ed['z'])
                    near(ed['p'],ed['pre_p'],1e-10);near(ed['rt'],ed['pre_rt'],1e-10);near(ed['K'],ed['pre_K'],1e-10)
                Wsum+=dt*sum(w*a['W_w'] for w,a in zip(W,rows));near(Wsum,m['Wsum'],1e-12)
                ledger=max(ledger,abs(ep['m_MS']-m0-Wsum));require(ledger<=P.CAPS['ledger_hard'],'prefix work hard cap')
                for key in maxima:
                    b=rk4_balance(prev['reads'][key],[a['reads'][key] for a in rows],ep['reads'][key],dt)
                    for k,v in b.items():near(v,m['balances'][key][k],1e-11)
                    prefix[key]+=b['defect'];volume[key]+=b['measure_defect'][0]
                    v=maxima[key];v['rate']=np.maximum(v['rate'],abs(np.array(b['rate'])));v['prefix']=np.maximum(v['prefix'],abs(prefix[key]));v['measure_rate']=max(v['measure_rate'],abs(b['measure_rate'][0]));v['measure_prefix']=max(v['measure_prefix'],abs(volume[key]))
                for a in [*rows,ep]:
                    for key,v in maxima.items():
                        v['hcm']=np.maximum(v['hcm'],abs(np.array(a['reads'][key]['hcm'])));v['jump']=max(v['jump'],mx(a['reads'][key]['max_internal_flux_jump']))
            previous=digest;lastz=ed['z'].copy();prev=ep
    require(set(j for r,j in expected if r==name)==set(range(len(paths))),'unbound or missing external frontier')
    if worst_sample:samples.append(worst_sample)
    exact={key:exact_sample(d,r,arm,n) for key,d,r in samples}
    failures=[]
    if len(paths)!=N+1:failures.append('INCOMPLETE_OR_REFUSED')
    for key,v in maxima.items():
        if arm=='Curved' and np.any(v['hcm']>C.HCM_CAP):failures.append(key+' HCM')
        if v['jump']>C.JUMP_CAP:failures.append(key+' jump')
        if n==256:
            if mx(v['rate'])>C.WEAK_RATE_CAP or mx(v['prefix'])>C.WEAK_PREFIX_CAP:failures.append(key+' scalar weak')
            if v['measure_rate']>C.VOLUME_RATE_CAP or v['measure_prefix']>C.VOLUME_PREFIX_CAP:failures.append(key+' volume weak')
    if arm=='Curved' and n==256 and ledger>P.CAPS['ledger_256']:failures.append('fine ledger')
    extra={}
    if len(paths)==N+1:
        if arm=='A':
            f,_=score_flux(flux_rows,n);pr=score_profile(dict(nodes=mesh(n).c,phi=lastz[:n],phi_t=lastz[n:]),n);extra=dict(flux=f,profile=pr)
            if f['status']!='pass' or pr['status']!='pass':failures.append('exact A flux/profile')
        else:
            ch=score_characteristic(char);extra=dict(characteristic=ch)
            if ch['status']!='pass':failures.append('characteristic')
    return clean(dict(run=name,arm=arm,n=n,per=per,accepted=len(paths)-1,expected=N,final=previous,wall_ledger=ledger,weak=maxima,exact_samples=exact,failures=failures,**extra))
def main():
    p=argparse.ArgumentParser();p.add_argument('results',type=Path);p.add_argument('--archive');p.add_argument('--expected-frontiers',type=Path,required=True);a=p.parse_args()
    results_dir=a.results;expected={}
    for l in a.expected_frontiers.read_text().splitlines():
        if not l.startswith('FRONTIER '):continue
        _,name,j,dig=l.split();key=(name,int(j));require(key not in expected,'duplicate frontier');expected[key]=dig
    results=[]
    for arm,n,per in C.ROSTER:
        name=P.run_id(arm,n,per)
        try:r=score_arm(a.results/name,expected,arm,n,per)
        except Exception as ex:r=dict(run=name,arm=arm,n=n,per=per,failures=[type(ex).__name__+': '+str(ex)])
        results.append(r);print(json.dumps(r,allow_nan=False),flush=True)
    failures=[];lookup={(r['arm'],r['n'],r['per']):r for r in results}
    def judge(a,b,floor,label):
        a,b=float(a),float(b)
        if b<=floor:return
        if a<=floor or b>a/4:failures.append(label)
    for arm in P.ARMS:
      for ni,nj in ((64,128),(128,256)):
        a,b=lookup[arm,ni,8],lookup[arm,nj,8]
        if any(r.get('accepted',-1)!=r.get('expected',-2) for r in (a,b)):continue
        for key,v in a['weak'].items():
          w=b['weak'][key]
          for op in ('rate','prefix'):
            for k,(x,y) in enumerate(zip(v[op],w[op])):
                if arm=='A' and k:continue
                judge(x,y,C.WEAK_FLOOR,f'{arm} {ni}->{nj} {key} {op} {k}')
          if arm=='Curved':
            for k,(x,y) in enumerate(zip(v['hcm'],w['hcm'])):judge(x,y,C.HCM_FLOOR,f'{arm} {ni}->{nj} {key} HCM {k}')
            for op in ('measure_rate','measure_prefix'):judge(v[op],w[op],C.VOLUME_FLOOR,f'{arm} {ni}->{nj} {key} {op}')
        if arm=='Curved':judge(a['wall_ledger'],b['wall_ledger'],P.CAPS['ledger_floor'],f'{arm} ledger {ni}->{nj}')
        if arm=='A':
            for k in ('rel_err_incident','rel_err_return','rel_err_ratio'):judge(a['flux'][k],b['flux'][k],P.FLUX_FLOOR,f'A flux {k} {ni}->{nj}')
            for f in ('phi','phi_t'):
                for k in ('L2','Linf'):judge(a['profile'][f][k],b['profile'][f][k],1e-12,f'A profile {f} {k} {ni}->{nj}')
            if 'phase_error' in a['profile']['phase'] and 'phase_error' in b['profile']['phase']:judge(a['profile']['phase']['phase_error'],b['profile']['phase']['phase_error'],1e-12,f'A phase {ni}->{nj}')
    half_step={}
    for arm in P.ARMS:
        a,b=lookup[arm,256,8],lookup[arm,256,16]
        if all(r.get('accepted',-1)==r.get('expected',-2) for r in (a,b)):
            half_step[arm]={'weak':{key:{op:clean(np.asarray(b['weak'][key][op])-a['weak'][key][op]) for op in ('rate','prefix','hcm','measure_rate','measure_prefix')} for key in a['weak']},'wall_ledger_delta':b['wall_ledger']-a['wall_ledger']}
    result=dict(status='FAIL' if failures or any(r['failures'] for r in results) else 'PASS',refinement_failures=failures,half_step=half_step,results=results)
    (results_dir.parent/'wall-r5-score.json').write_text(json.dumps(result,indent=1,allow_nan=False));print('VERDICT',result['status'],flush=True);return 0 if result['status']=='PASS' else 2
if __name__=='__main__':sys.exit(main())

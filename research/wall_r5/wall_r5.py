"""Detached wall motion, opt-in exactly one invocation per roster arm.
New observer reads actual physical stage and accepted endpoint. No replay of
old r4 outcomes. Atomic immutable per-macrostep NPZ, external frontier log.
"""
import os,sys,json,hashlib,tempfile,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT/'dependencies/card5-archive'),str(ROOT/'dependencies/r4-start')]
if '--archive' not in sys.argv:sys.argv+=['--archive',str(ROOT/'dependencies/card5-archive')]
import numpy as np
from numpy.polynomial import Polynomial as Poly
import wall_pins as P
import card_r5 as C
from crossing import clean,sha_array
from raw_start import startup,verify
from start_preflight import JoinedCollared
from still4 import bodies
from mesh import Mesh
from capture import observed_call
from weak_reader import actual_panels,read,rk4_balance,field_poly,Panel,COLLARS,WEIGHTS,require,mx,polynomial,integral_from_right
from wall_runner import guard_packets, ArmA,ArmTwo,locate_panel,leg_eval
from wall_scorer import reconstruct_wall_pressure
from functools import lru_cache
W=(1/6,1/3,1/3,1/6);OFF=(0.,.5,.5,1.)
PANEL_KEYS=('x','dr','X','N','B','A','sl','ft','sp','Np','shift_integrand','A_integrand')
@lru_cache(None)
def mesh(n):return Mesh(n,12)
def compact(raw):
    n=(len(raw['z'])-9)//6;m=mesh(n)
    # Whole donor topology tested by actual_panels on original full arrays.
    ids=np.flatnonzero((raw['act']<=n)&(raw['act']>=np.searchsorted(m.edge,12-max(COLLARS),side='right')-1))
    # Direct 1:1 chart; any unexpected dynamic cut in collar is refused.
    require(len(ids)>0 and np.array_equal(raw['act'][ids],np.arange(raw['act'][ids][0],n+1)),'collar raw parent topology')
    require(not np.any(raw['q_on'][:,raw['act'][ids]]),'collar has moving correction')
    return {k:np.asarray(raw[k])[ids] for k in PANEL_KEYS}|dict(parent=raw['act'][ids],z=raw['z'],rhs=raw['rhs'],K=raw['K'],Kt=raw['Kt'],Aw=raw['Aw'],FAw=raw['FAw'],k=raw['k'],beta=raw['beta'],rt=raw['rt'],p=raw['p'],res=raw['res'],role=raw['role'],state_sha256=raw['state_sha256'])
def compact_panels(d):
    z=d['z'];n=(len(z)-9)//6;m=mesh(n);parents=d['parent']
    require(np.array_equal(parents,np.arange(np.searchsorted(m.edge,12-max(COLLARS),side='right')-1,n+1)),'missing or extra collar panel')
    require(np.max(z[-5:-3])+8*m.h<12-max(COLLARS),'packet support in collar')
    lo=m.edge[parents];hi=m.edge[parents+1]
    require(mx(d['x']-(lo+hi)[:,None]/2-(hi-lo)[:,None]/2*m.z)<1e-13 and mx(d['dr']-(hi-lo)[:,None]/2*m.w)<1e-13,'collar node binding')
    fields=np.concatenate([z[:n][None],z[2*n+4:-5].reshape(2,2,n)[:,0]])
    rhs=d['rhs'];rates=np.concatenate([rhs[:n][None],rhs[2*n+4:-5].reshape(2,2,n)[:,0]])
    ends=[z[-1]**-.5,1.,0.,float(d['FAw'])];pan=[];err=np.zeros(6)
    for i in reversed(range(len(parents))):
        h=(hi[i]-lo[i])/2;r=Poly([(hi[i]+lo[i])/2,h]);g=[integral_from_right(polynomial(m.z,d[key][i]),h,e) for key,e in zip(('sp','Np','shift_integrand','A_integrand'),ends)]
        ends=[a(-1.) for a in g];q=tuple(field_poly(m,parents[i],r,a) for a in fields);v=tuple(field_poly(m,parents[i],r,a) for a in rates)
        p=Panel(lo[i],hi[i],int(parents[i]),*g,q,v)
        _,_,X,N,B,A,_,q1,_,_=p.values(m.z)
        err=np.maximum(err,[mx(X-d['X'][i]),mx(N-d['N'][i]),mx(B-d['B'][i]),mx(A-d['A'][i]),mx(q1[0]-d['sl'][i]),mx(v[0](m.z)-d['ft'][i])]);pan.append(p)
    require(max(err)<=C.REPLAY_CAP,'compact primitive replay')
    return pan[::-1],err
def flat_panels(z):
    n=len(z)//2;m=mesh(n);q,v=np.split(z,2);out=[]
    for i,(lo,hi) in enumerate(zip(m.edge[:-1],m.edge[1:])):
        if hi<=12-max(COLLARS):continue
        r=Poly([(lo+hi)/2,(hi-lo)/2]);Z=Poly([0.])
        out.append(Panel(lo,hi,i,Poly([1.]),Poly([1.]),Z,Z,(field_poly(m,i,r,q),Z,Z),(field_poly(m,i,r,v),Z,Z),Z))
    return out
def observer(pan,args):
    reads={}
    for ell in COLLARS:
        for w in WEIGHTS:
            a=read(pan,ell,w,*args,certify=False)
            b=read(pan,ell,w,*args,order=12,certify=False)
            gap=max(mx(np.array(a[k])-b[k]) for k in ('hcm','moment','conservative','measure_moment','measure_rhs'))
            require(gap<=C.GAUSS_CHECK,'independent GL12/24 difference')
            a['gauss12_24_gap']=gap;reads[f'{ell}/{w}']=a
    return reads
def wall_record(pan,z,arm,K,Aw,k,beta,ap):
    r,s,X,N,B,A,q,q1,a,a1=pan[-1].values(1.)
    v=np.array([f(1.) for f in pan[-1].v])
    require(abs(r-12)<1e-13,'actual wall radius')
    # Independent represented gauge derivatives, not old eight-centre fit.
    Xp=-2*s**-3*pan[-1].s.deriv()(1.)/pan[-1].half;Np=pan[-1].N.deriv()(1.)/pan[-1].half
    require(max(abs(N-1),abs(B),abs(Xp),abs(Np))<=P.CAPS['gauge'],'represented wall gauge')
    Xw=1. if arm=='A' else float(z[-1]);require(abs(X-Xw)<1e-12 and abs(A-Aw)<1e-12,'wall anchor')
    Ra=12/Xw;Uw=-Ra*(K/3-Aw/2)
    wf=dict(phi_w=q[0],phi_r_w=q1[0],phi_t_w=v[0],S_w=q[1],S_r_w=q1[1],S_t_w=v[1],D_w=q[2],D_r_w=q1[2],D_t_w=v[2],N_w=N,B_w=B,X_w=Xw,U_w=Uw,beta=beta,k=k)
    rec=dict(wall_fields=wf,aperture=ap,X_w=Xw,R_a=Ra,U_w=Uw,K_w=K,A_w=Aw,N_w=N,B_w=B,gauge=[N-1,B,Xp,Np])
    pr=reconstruct_wall_pressure(rec,arm);rec.update(p_r=pr,W_w=-.5*Ra**2*pr*Uw,m_MS=.5*Ra*Uw**2)
    return clean(rec)
def row_a(z,rhs,t,S):
    p=flat_panels(z);n=S.n;q,v=np.split(z,2)
    pa,pr,va=S.at(q,v,P.R_AP)
    ap=dict(phi=pa,phi_r=pr,phi_t=va,N=1.,X=1.,B=0.,flux_density_flat=4*np.pi*P.R_AP**2*(-va*pr),phi_char_flux=-va*pr)
    row=wall_record(p,z,'A',0.,0.,0.,0.,ap);row.update(t=t,state_sha256=sha_array(z),reads=observer(p,[0.,0.,0.,0.]))
    return row,dict(z=z.copy(),rhs=rhs.copy())
def row_two(T,z,kap,t,arm):
    guard_packets(z[-5:-3],-1,T.h,t,arm=arm)
    T.last=None;T.miss=0.;T.signed_width=0.
    raw,o=observed_call(T,z,kap,lambda:T.solve(z,kap,-1))
    pan,err=actual_panels(raw)
    d=compact(raw);pan2,err2=compact_panels(d)
    require(max(mx(err),mx(err2))<=C.REPLAY_CAP,'primitive check')
    # old aperture implementation only; no point H/C/M/ATP reader.
    holder=object.__new__(ArmTwo);holder.T=T;holder.n=T.n;holder.arm=arm
    ap=holder.aperture(o,z)
    ai,lo,hi=locate_panel(raw['x'],raw['dr'],P.R_AP);parent=int(raw['act'][ai])
    require(parent<=T.n and not np.any(raw['q_on'][:,parent]),'aperture moving correction')
    d.update(ap_parent=np.array(parent),ap_bounds=np.array([lo,hi]),**{'ap_'+key:raw[key][ai].copy() for key in ('x','dr','X','N','B','ft','sl')})
    args=[float(raw[k]) for k in ('K','Kt','k','beta')]
    row=wall_record(pan2,z,arm,args[0],float(raw['Aw']),args[2],args[3],ap)
    require(abs(row['p_r']-float(T.wall(z[:T.n+2],o['xt'],z[2*T.n+4:-5].reshape(2,2,T.n)[:,0],raw['SDt'])))<1e-12,'wall pressure solver parity')
    if arm=='B':require(np.all(raw['X']==1)&np.all(raw['N']==1)&np.all(raw['B']==0)&np.all(raw['A']==0),'flat geometry')
    row.update(t=t,state_sha256=sha_array(z),kap=float(kap),reads=observer(pan2,args),primitive_replay=err2.tolist(),res=float(mx(o['res'])))
    return row,d,o
def frame(o):
    mc=np.linalg.solve(o['M'],o['C'].T);return (o['C'].copy(),mc@np.linalg.inv(o['C']@mc))
def project(T,z,F,kap):
    import jax.numpy as jnp
    y=z.copy();cm=np.array(T.con(jnp.array(y[-5:-3]),jnp.array([-1.,kap,.5])))
    y[:T.n+2]-=F[1]@np.linalg.solve(cm@F[1],cm@y[:T.n+2])
    return y,cm
def stage_two(T,z,F,kap,t,arm):
    y,cm=project(T,z,F,kap);row,d,o=row_two(T,y,kap,t,arm)
    require(mx(cm-o['C'])<1e-12,'same projected C')
    k=o['zt'].copy();j=slice(T.n+2,2*T.n+4)
    w=np.linalg.solve((cm@F[1]).T,F[1].T@k[j])
    k[j]-=cm.T@w;k[-3:-1]-=o['Cr'].T@w;k[:T.n+2]-=F[1]@(F[0]@k[:T.n+2])
    d.update(trial=z.copy(),chart=k.copy(),C=o['C'],Cr=o['Cr'])
    return k,row,d
def seat(T,x,F,kap,t,arm):
    y,cm=project(T,x,F,kap)
    guard_packets(y[-5:-3],-1,T.h,t,arm=arm);T.last=None;T.miss=0.
    a=T.solve(y,kap,-1);F1=frame(a);j=slice(T.n+2,2*T.n+4);nu=-F1[1].T@y[j]
    before=y.copy();y[j]+=a['C'].T@nu;y[-3:-1]+=a['Cr'].T@nu
    row,d,b=row_two(T,y,kap,t,arm)
    require(max(mx(a['p']-b['p']),abs(a['K']-b['K']),mx(a['rt']-b['rt']))<=1e-10,'seat changed physical rates')
    d.update(trial=x.copy(),projected=before,C=a['C'],Cr=a['Cr'],M=a['M'],nu=nu,frame0=F1[0],frame1=F1[1],pre_p=a['p'],pre_rt=a['rt'],pre_K=a['K'])
    return y,F1,row,d
def atomic_npz(path,meta,arrays):
    require(not path.exists(),'existing immutable receipt')
    fd,tmp=tempfile.mkstemp(dir=path.parent,prefix='.trial-')
    try:
        with os.fdopen(fd,'wb') as f:
            np.savez_compressed(f,meta=np.array(json.dumps(clean(meta),sort_keys=True,separators=(',',':'),allow_nan=False)),**arrays);f.flush();os.fsync(f.fileno())
        os.link(tmp,path);os.unlink(tmp)
        fd=os.open(path.parent,os.O_DIRECTORY);os.fsync(fd);os.close(fd)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)
    return hashlib.sha256(path.read_bytes()).hexdigest()
def packed(d,prefix):return {prefix+k:np.asarray(v) for k,v in d.items()}
def take_profile(z,arm,n):
    return dict(nodes=mesh(n).c.tolist(),phi=z[:n].tolist(),phi_t=None) # filled actual rate below
def run(arm,n,per,out,enable):
    out.mkdir(parents=True,exist_ok=False);N,dt=P.step_rule(n,per);name=P.run_id(arm,n,per)
    if arm=='A':
        S=ArmA(n,Mesh);z=np.r_[S.phi,S.v];rhs=np.r_[*S.rhs(*np.split(z,2))]
        row,d=row_a(z,rhs,0.,S);F=None
        raw=dict(q=z[:n],T=z[n:],c=S.m.c);pp,vv=P.pulse_initial(S.m.c)
        require(mx(raw['q']-pp)==0 and mx(raw['T']-vv)==0,'A raw exact pulse')
        witness=dict(scope='isolated exact compact outgoing pulse before basis',wall_qprime=0.,wall_D3=0.,support=list(P.PULSE_SUPPORT))
    else:
        T=JoinedCollared(n,**bodies['usual'],receiver_m=n,enabled=True,wrong='flat' if arm=='B' else '');T.signed_width=0.
        (z,kap,o,_,_,_),raw=startup(T,T.make_collared,r=C.PACKETS_R,p=C.PACKETS_P,big=1.,order=-1,use_collar=True,add_pulse=True)
        witness=verify(raw);F=frame(o);z,F,row,d=seat(T,z,F,kap,0.,arm)
    meta=dict(run=name,arm=arm,n=n,per=per,steps=N,dt=dt,step=0,previous='GENESIS',endpoint=row,raw_witness=witness)
    arrays=packed(d,'e_')|packed(raw,'raw_')
    head=atomic_npz(out/'000000.npz',meta,arrays);print('FRONTIER',name,0,head,flush=True)
    if not enable:return
    m0=row['m_MS'];Wsum=0.;prev=row;prev_z=z.copy()
    for j in range(1,N+1):
        t=(j-1)*dt;ks=[];rows=[];ds=[]
        for i,off in enumerate(OFF):
            x=z.copy() if i==0 else z+dt*off*ks[-1]
            if arm=='A':
                k=np.r_[*S.rhs(*np.split(x,2))];a,b=row_a(x,k,t+off*dt,S);b.update(trial=x.copy(),chart=k.copy())
            else:k,a,b=stage_two(T,x,F,kap,t+off*dt,arm)
            a.update(ordinal=i+1,weight=W[i],dt=dt,trial_state_sha256=sha_array(x));ks.append(k);rows.append(a);ds.append(b)
        y=z+dt*sum(w*k for w,k in zip(W,ks))
        if arm=='A':
            k=np.r_[*S.rhs(*np.split(y,2))];ep,e=row_a(y,k,j*dt,S);new=y;Fnew=None;e['trial']=y.copy()
        else:new,Fnew,ep,e=seat(T,y,F,kap,j*dt,arm)
        stepW=dt*sum(w*a['W_w'] for w,a in zip(W,rows))
        require(abs(ep['m_MS']-m0-(Wsum+stepW))<=P.CAPS['ledger_hard'],'hard prefix wall ledger')
        balances={key:rk4_balance(prev['reads'][key],[a['reads'][key] for a in rows],ep['reads'][key],dt) for key in prev['reads']}
        meta=dict(run=name,arm=arm,n=n,per=per,steps=N,dt=dt,step=j,previous=head,stages=rows,endpoint=ep,balances=balances,Wsum=Wsum+stepW)
        arrays=packed(e,'e_')
        for i,d in enumerate(ds):arrays.update(packed(d,f's{i+1}_'))
        head=atomic_npz(out/f'{j:06d}.npz',meta,arrays)
        print('FRONTIER',name,j,head,flush=True)
        # Nothing published to caller before complete durable snapshot.
        z,F,prev,Wsum=new,Fnew,ep,Wsum+stepW
    print('NUMERICAL_END',name,head,flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument('--archive');p.add_argument('--arm',required=True,choices=P.ARMS);p.add_argument('--n',type=int,required=True);p.add_argument('--per',type=int,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--enable-reviewed-motion',action='store_true');a=p.parse_args()
    require((a.arm,a.n,a.per) in C.ROSTER,'unfrozen roster')
    if a.enable_reviewed_motion:require(os.environ.get('WALL_R5_QUALIFIED')=='yes' and os.environ.get('GITHUB_ACTIONS')=='true','motion only on qualified repo runner')
    import jax;jax.config.update('jax_enable_x64',True)
    try:run(a.arm,a.n,a.per,a.out,a.enable_reviewed_motion)
    except Exception as ex:
        print('REFUSED',type(ex).__name__,str(ex),flush=True);raise
if __name__=='__main__':main()

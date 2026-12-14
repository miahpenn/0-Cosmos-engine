"""Explicit research runner. Zero default emission; no engine registration."""
from math import exp,sqrt,pi,isfinite
from pathlib import Path
import json,sys
import numpy as np
from pinned import PIN,pins,load_sources
from law import family,gate,J0,E0,P0,ratio,w0
from resolved import Population,rhs,project

cos=load_sources().cosmos
p=cos.CosmosParams()
B=p.beta_D
K=8*pi
L=p.sd_lambda
_,_,today,t0,c,b,r,z,s=cos.state_vector(cos.construct_present_day(),p)
u0=exp(-2*B*today)
st=(c+s)*.93*sqrt(4/(1+3*u0))
cold=(c+s)*.07/sqrt(u0)
# Conversion to gravitating units for a representative ensemble.
number=st*L/(K*E0)
weight=number*K/L
initial=st+cold+b+r+z+t0*t0/2+cos.potential(0.,p)
H0=sqrt(initial/3)
Y=np.array([1.,H0,0.,t0,J0])
EMPTY=np.empty((0,3)) # comoving q, comoving number in gravity units, birth time

def check(x,y,label,toy=False):
    gate(isfinite(x) and isfinite(y) and abs(x-y)<=abs(y)*1e-10+(1e-12 if toy else 1e-20),label)

def diagnostics(obs,ref):
    bad=[]
    for k,v in ref.items():
        try:check(obs[k],v,k,k in ('Jdot','q','omega','debit','credit'))
        except ValueError:bad.append(k)
    return bad

def stage(y,coh,on=False):
    a,H,f,t,J=y
    u=exp(-2*B*f)
    E,w,Eu,P=family(J,u)
    if not on:P=0.
    qbirth=a*sqrt(4*w*w-2*u)
    rate=weight*P/(2*w)
    jdot=-P/w
    # Energy in a unit comoving volume. Existing cohorts keep their birth q.
    q,n,_=coh.T
    k2=(q/a)**2
    eps=np.sqrt(k2+2*u)
    hot=n@eps
    press=n@(k2/eps)/3
    trace=hot-3*press
    qh=B*trace
    red=-3*H*press
    mass=-t*qh
    stone=weight*E
    dr=cold*sqrt(u)
    qs=B*2*u*Eu*weight
    qc=B*dr
    v=cos.potential(f,p)
    dv=cos.dV_dphi(f,p)
    vol=a**3
    density=(stone+dr+hot+b+r/a+z/vol)/vol+.5*t*t+v
    pressure=(press+r/(3*a)+z/vol)/vol+.5*t*t-v
    kick=(qs+qc+qh)/vol
    dy=np.array([H*a,-.5*(density+pressure),t,-3*H*t-dv+kick,jdot])
    # Independent mass-shell and signed-leg checks (comoving except per-stone rows).
    omega=sqrt((qbirth/a)**2+2*u)
    born=rate*omega
    debit=w*jdot
    expected=weight*P
    tr=n@(2*u/eps)
    qr=B*tr
    sr=stone*B*(2*u*Eu/E)
    cr=cold*B*exp(-B*f)
    obs=dict(Jdot=jdot,debit=debit,credit=born/weight,omega=omega,q=qbirth,
             loss=weight*debit,gain=born,redshift=red,hot_mass=mass,hot_source=qh,
             stone_mass=-t*qs,cold_mass=-t*qc,scalar_gain=kick*vol*t)
    ref=dict(Jdot=-P/w,debit=-P,credit=P,omega=2*w,q=sqrt((2*a*w)**2-2*u*a*a),
             loss=-expected,gain=expected,redshift=-H*(n@(eps-2*u/eps)),
             hot_mass=-t*qr,hot_source=qr,stone_mass=-t*sr,cold_mass=-t*cr,
             scalar_gain=t*(qr+sr+cr))
    gate(not diagnostics(obs,ref),diagnostics(obs,ref))
    check(born+debit*weight,0.,'paired power')
    check(mass-t*(qs+qc)+kick*vol*t,0.,'mass work')
    gate(np.all(np.isfinite(dy)) and np.all(eps>0) and a>0 and H>0,'bad state')
    return dy,dict(y=y.tolist(),u=u,E=E,w=w,P=P,charge=2*u*Eu/E,stone=stone,hot=hot,
                   energy=density*vol,pdv=3*H*vol*pressure,pressure=pressure,
                   hot_pressure=press,rate=rate,legs=obs,oracle=ref)

def birth(coh,record,dt,time):
    if not record['rate']:return coh
    return np.vstack((coh,[record['legs']['q'],dt*record['rate'],time]))

def faults(row,stale):
    obs,ref=row['legs'],row['oracle']
    changes={'omitted_debit':dict(debit=0.),'omitted_gain':dict(gain=0.),
             'reversed_credit':dict(credit=-obs['credit']),
             'balanced_double':{k:2*obs[k] for k in ('loss','gain','Jdot','debit','credit')},
             'stale_q':dict(q=stale),'dust_charge':dict(hot_source=B*row['hot']),
             'omit_redshift':dict(redshift=0.),'duplicate_mass_pair':dict(
                 hot_mass=2*obs['hot_mass'],scalar_gain=obs['scalar_gain']-obs['hot_mass'])}
    result={}
    for name,mods in changes.items():
        bad=diagnostics(obs|mods,ref)
        gate(set(mods)<=set(bad),name)
        result[name]=bad
    return result

def run(N,on=False):
    dt=1/N
    y=Y.copy()
    cohorts=EMPTY
    work=emitted=red=mass=0.
    records=[]
    for i in range(N):
        k,start=stage(y,cohorts,on)
        mid=y+.5*dt*k
        provisional=birth(cohorts,start,.5*dt,i*dt)
        d,m=stage(mid,provisional,on)
        new=y+dt*d
        time=(i+.5)*dt
        cohorts=birth(cohorts,m,dt,time)
        _,end=stage(new,cohorts,on)
        legs=m['legs']
        check(new[4]-y[4],-dt*m['P']/m['w'],'accepted action',True)
        if on:
            q,n,when=cohorts[-1]
            check(n*sqrt((q/mid[0])**2+2*m['u']),dt*weight*m['P'],'accepted credit')
            gate(when==time and (i==0 or q!=cohorts[-2,0]),'birth identity')
        work+=dt*m['pdv']
        emitted+=dt*legs['gain']
        red+=dt*legs['redshift']
        mass+=dt*legs['hot_mass']
        step=(end['energy']-start['energy']+dt*m['pdv'])/initial
        cum=(end['energy']-initial+work)/initial
        hot=end['hot']-emitted-red-mass
        # Chain rule of the action law including the simultaneous medium work.
        stone_err=end['stone']-start['stone']-dt*(legs['loss']+legs['stone_mass'])
        gate(max(abs(step),abs(cum))<=(2e-8 if N==128 else 1e-6),'total energy')
        records.append(dict(time=(i+1)*dt,start=start,mid=m,end=end,step=step,cum=cum,
                            hot_error=hot,stone_error=stone_err))
        y=new
    if on:
        gate(len(cohorts)==N and red<0 and emitted>0,'redshift')
        if N==128:gate(abs(hot)/emitted<1e-6,'hot balance')
    summary=dict(N=N,emission=on,endpoint=y.tolist(),emitted=emitted,redshift=red,
        mass_work=mass,hot=end['hot'],hot_fraction_error=abs(hot)/emitted if on else None,
        pressure_work=work,delta_energy=end['energy']-initial,final_error=cum,
        worst_step=max(abs(x['step']) for x in records),worst_cumulative=max(abs(x['cum']) for x in records),
        max_stone_error=max(abs(x['stone_error']) for x in records))
    return dict(summary=summary,cohorts=cohorts.tolist(),steps=records,
                faults=faults(m,cohorts[0,0]) if on else {})

def matched_off(N):
    # Use the same RK coordinates on each side. Invert the split at each stage.
    # The projected resolved side never calls cosmos_rhs.
    def resolved(y):
        a,H,f,t,c,b,r,z,s=y
        u=exp(-2*B*f)
        stone=s*(1+3*u)
        x=Population(a,H,f,t,stone,0.,c-3*u*s,b,r,z,J0,1.)
        d,_=rhs(cos,x,p,enabled=True)
        return np.array(project(x,d,p))
    def step(y,F):
        return y+F(y+F(y)*(.5/N))/N
    x=np.array([1.,H0,0.,t0,cold+.75*st,b,r,z,.25*st])
    y=x.copy()
    rows=[]
    for i in range(N):
        x=step(x,resolved)
        y=step(y,lambda state:np.array(cos.cosmos_rhs(state,p)))
        err=abs(x-y)
        gate(np.all(err<=1e-10*abs(y)+1e-18),('off',i,err))
        rows.append(dict(resolved=x.tolist(),reference=y.tolist(),max_rel=max(err/np.maximum(abs(y),1e-300))))
    return rows

def main():
    result=dict(pin=PIN,blobs=pins,python=sys.version,numpy=np.__version__,ruler=L,weight=weight,
                number=number,charge=ratio,J0=J0,E0=E0,w0=w0,P0=P0,initial_energy=initial,runs=[])
    print('lambda, number, initial',L,number,initial)
    for N in (16,32,64,128):
        off=matched_off(N)
        control=run(N)
        x=run(N,True)
        print(x['summary'],max(v['max_rel'] for v in off),flush=True)
        result['runs'].append(dict(reference=off,control=control,X2=x))
    for key,floor in [('J',1e-11),('hot',1e-20)]:
        data=[d['X2']['summary'] for d in result['runs']]
        values=[d['endpoint'][4] if key=='J' else d['hot'] for d in data]
        diff=abs(np.diff(values))
        gate(all(b<a or b<=floor for a,b in zip(diff,diff[1:])),key)
    Path('receipt.json').write_text(json.dumps(result,allow_nan=False,separators=(',',':')))

if __name__=='__main__':main()

# Toy evolution, identical integrator/diagnostics to v5 ringrun2.py; initial data from file or bare stationary.
import sys;sys.path.insert(0,'/home/claude/v5/ringkit');sys.path.insert(0,'.')
import numpy as np, time
def run(s,d,ps,pd,dr,dt,T,rmax,sponge,observe):
    r=(np.arange(int(round(rmax/dr)))+0.5)*dr;N=len(r)
    sig=0.3*np.clip((r-sponge)/30,0,1)**2
    capture_setup(r,sig)
    def lap(f,bg=0.0,velocity=None):
        q=r*f; ghost=(r[-1]+dr)*bg; ghost=ghost if velocity is None else ghost + cos_phase*r[-1]*(f[-1]-bg) - sin_phase*r[-1]*velocity[-1]/omega_v; e=np.concatenate(([-q[0]],q,[ghost]));return (e[2:]-2*e[1:-1]+e[:-2])/dr**2/r
    def acc(s,d,ps,pd): return lap(s)-(s+0.5*s**3+1.5*s*d*d)-sig*ps, lap(d,np.sqrt(2),pd)-(-d+1.5*s*s*d+0.5*d**3)-sig*pd
    J=[int(round(x/dr)) for x in (15,25,40)];prb=[int(round(x/dr)) for x in (10,15,20,25,30,40)]
    vol=4*np.pi*r**2*dr;rf=np.arange(N+1)*dr
    def energy(s,d,ps,pd):
        V=0.5*s*s-0.5*d*d+(s**4+6*s*s*d*d+d**4)/8+0.5;ce=(0.5*ps**2+0.5*pd**2+V)*vol
        gs=np.diff(s)/dr;gd=np.diff(d)/dr;ge=0.5*(gs**2+gd**2)*4*np.pi*rf[1:N]**2*dr
        return [ce[:j].sum()+ge[:j-1].sum() for j in J]
    def ff2(s,d,ps,pd):
        o=[]
        for j in J:
            gs=(s[j]-s[j-1])/dr;gd=(d[j]-d[j-1])/dr;A=4*np.pi*(j*dr)**2
            o+=[-0.5*(ps[j]+ps[j-1])*gs*A,-0.5*(pd[j]+pd[j-1])*gd*A]
        return o
    s,d,ps,pd=[a.copy() for a in (s,d,ps,pd)]
    a,b=acc(s,d,ps,pd);n=int(round(T/dt));re=int(round(0.2/dt));F2=np.zeros(6);rows=[];snaps={}
    for i in range(n+1):
        capture_boundary(i,s,d,ps,pd,a,b)
        if i%re==0: observe(i*dt,r,s,d,ps,pd)
        if i%re==0: rows.append([i*dt,s[0],*[d[j] for j in prb],*energy(s,d,ps,pd),*F2])
        if i%int(round(150/dt))==0:
            for k,v in (('s',s),('ps',ps),('d',d),('pd',pd)):snaps['t%d_%s'%(round(i*dt),k)]=v.copy()
        if i==n: break
        F2+=np.array(ff2(s,d,ps,pd))*dt
        ps+=0.5*dt*a;pd+=0.5*dt*b;capture_drift(i,ps,pd);s+=dt*ps;d+=dt*pd;a,b=acc(s,d,ps,pd);ps+=0.5*dt*a;pd+=0.5*dt*b
    return np.array(rows),r,snaps
# rows: t,s0,d@10,15,20,25,30,40 (2-7),E<15,<25,<40 (8-10),cumflux S15,D15,S25,D25,S40,D40 (11-16)

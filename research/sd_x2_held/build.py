"""Static reconstruction of the missing J and harmonic split. Run from X2."""
from pathlib import Path
import hashlib,json
import numpy as np

def verify(path,digest):
    data=Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest()!=digest:
        raise RuntimeError(path)
    return data

verify('archive/family.npy','a56ed18f25bbab4787b2e59e0f837f948c3f98058ca55c03db5cecbf16bddb0a')
table=np.load('archive/family.npy',allow_pickle=True).item()
src=verify('archive/hbu.py','7e76fc89acc6c164892ab46bb9bcadffb7d4339a8cc72488541ee3d2e774a9bf')
# Use original field, energy, amplitude and flux methods. Replace sparse solver only.
exec(src.decode().replace('import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl','import numpy as np'))

def require(b,why):
    if not b: raise ValueError(why)

# Non-symmetric real radiation blocks require distinct upper and lower couplings.
def solve_tri(A,b):
    # Serial block LU. Nine fields; both Newton right-hand sides solved together.
    n=len(A)
    Z=np.empty((n,9,11))
    I=np.eye(9)*400
    for i in range(n):
        if i:
            A[i]-=400*Z[i-1,:,:9]
            b[i]-=400*Z[i-1,:,9:]
        Z[i]=np.linalg.solve(A[i],np.column_stack((I,b[i])))
    x=Z[:,:,9:].copy()
    for i in range(n-2,-1,-1):
        x[i]-=Z[i,:,:9]@x[i+1]
    return x

def solve(w,u,seed=None,width=1.75):
    set_u(u)
    H=HB(w,(1,3),(0,2,4),dr=.05,R=120)
    r=H.r[:,None]
    x=np.zeros((H.N,9)) if seed is None else seed.copy()
    if seed is None:
        x[:,0]=1.61*np.exp(-.5*(H.r/width)**2)
        x[:,4]=-.8*np.exp(-.5*(H.r/width)**2)
    basis=np.array([np.sin(n*H.th) if p else np.cos(n*H.th) for f,n,p in H.U])
    proj=basis.T*(np.array([2,2,2,2,1,2,2,2,2])/H.M)
    A=np.diag([(n*w)**2-800 for f,n,p in H.U])
    edge=np.zeros_like(A)
    for i,(f,n,p) in enumerate(H.U):
        if p: continue
        z=400*np.exp(1j*H.k(f,n)*H.dr)
        edge[i,i]=z.real
        if n: edge[i:i+2,i:i+2]=[[z.real,-z.imag],[z.imag,z.real]]
    G=np.zeros_like(A)
    G[0,1]=2*w
    G[1,0]=-2*w
    def system(x,g,jac=False):
        s=x[:,:4]@basis[:4]
        d=x[:,4:]@basis[4:]+np.sqrt(2*u)
        L=A+g*G
        y=x*r
        F=y@L.T
        F[1:]+=400*y[:-1]
        F[:-1]+=400*y[1:]
        F[0]-=400*y[0]
        F[-1]+=edge@y[-1]
        F[:,:4]-=r*((s*(1+.5*s*s+1.5*d*d))@proj[:,:4])
        F[:,4:]-=r*((d*(-u+.5*d*d+1.5*s*s))@proj[:,4:])
        norm=max(np.max(abs(F/r)),abs(x[0,1]))
        if not jac:return norm
        J=np.broadcast_to(L,(H.N,9,9)).copy()
        J[0]-=400*np.eye(9)
        J[-1]+=edge
        v=1.5*(s*s+d*d)
        for i,j,h in [(slice(4),slice(4),1+v),(slice(4),slice(4,None),3*s*d),
                      (slice(4,None),slice(4),3*s*d),(slice(4,None),slice(4,None),v-u)]:
            J[:,i,j]-=((h[:,None,:]*basis[j])@proj[:,i]).transpose(0,2,1)
        return norm,F,J
    g=0.
    for it in range(50):
        norm,F,J=system(x,g,True)
        if norm<1e-10: break
        Y=solve_tri(J,np.stack((-F,-(x*r)@G.T),axis=2))
        dg=(-x[0,1]*r[0,0]-Y[0,1,0])/Y[0,1,1]
        dx=(Y[:,:,0]+dg*Y[:,:,1])/r
        step=1.
        while step>1e-4 and system(x+step*dx,g+step*dg)>=norm:step/=2
        if step<=1e-4:raise ValueError(('stalled',it,norm))
        x+=step*dx
        g+=step*dg
    require(norm<1e-10 and x[0,0]>.5,('solve',w,u,norm,x[0,0]))
    y=x.T.ravel()
    mask=H.r<60
    act=sum((n*w)**2*abs(H.amp(y,f,n))**2/2 for f,n,p in H.U if n and not p)
    action=np.sum((act*4*np.pi*H.r**2*H.dr)[mask])/w
    E=H.energy(y,60)[0]
    e25=H.energy(y,25)[0]
    ref=dict(table[u])[w]
    flux=H.flux(y,40)[1]
    H.dh=(0,4)
    four=H.flux(y,40)[1]
    H.dh=(0,2)
    two=H.flux(y,40)[1]
    require(abs(flux-two-four)<1e-16 and abs(e25/ref['E']-1)<1e-7 and abs(flux/ref['fD']-1)<1e-7,(w,u,e25,flux))
    row=dict(w=w,u=u,J=action,E=ref['E']+(E-e25),P=ref['fD']-four,P4=four,
             E25=ref['E'],Ptotal=ref['fD'],residual=norm,iterations=it,flux_error=flux-ref['fD'],energy_error=e25-ref['E'])
    print(w,u,it,action,row['P'],flush=True)
    return x,row

if __name__=='__main__':
    center,host=solve(1.8995,1.)
    dot=next(z['grid_host'] for z in json.load(open('archive/action_grid.json')) if 'grid_host' in z)
    for k in ('J','E'):require(abs(host[k]/dot[k]-1)<1e-7,k)
    require(abs(host['P']/.000620-1)<.01,'power')
    rows=[]
    for u in (1.,.98,1.02):
        seed,row=(center,host) if u==1 else solve(1.8995,u,center)
        rows.append(row)
        for direction in (-1,1):
            last=seed
            for i in range(1,4):
                last,d=solve(round(1.8995+.01*direction*i,4),u,last)
                rows.append(d)
        require(np.all(np.diff([d['J'] for d in sorted(rows,key=lambda z:z['w']) if d['u']==u])<0),'branch')
    Path('knots.json').write_text(json.dumps(rows,indent=2,allow_nan=False))

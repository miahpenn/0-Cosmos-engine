"""Capture the actual entering initializer operands immediately before xi projection."""
import hashlib,inspect,sys
import numpy as np
from card_r5 import RAW_BEND_CAP,RAW_REPLAY_CAP
from crossing import sha_array
from wall_pins import R,collar_W,pulse_initial
def require(b,s):
    if not b:raise ValueError(s)
def startup(T,fn,**kw):
    method=fn.__func__
    lines,start=inspect.getsourcelines(method)
    line=start+next(i for i,x in enumerate(lines) if 'xi = xi - Z.T' in x)
    records=[]
    def local(f,event,arg):
        if event=='line' and f.f_lineno==line:
            l=f.f_locals
            keys=('r','p','J','u','Ft','Jt','W','b','sd','sdt','q','T','cc','ct','xi','Z','loc','locr','o','phi_p','phit_p','off')
            rec={a:np.asarray(l[a]).copy() for a in keys}
            rec['c']=T.m.c.copy()
            rec['amp']=np.array(l['amp']);rec['speed']=np.array(l['speed']);rec['big']=np.array(l['big'])
            records.append(rec)
        return local
    def trace(f,event,arg):return local if event=='call' and f.f_code is method.__code__ else None
    require(sys.gettrace() is None,'trace already active')
    sys.settrace(trace)
    try:result=T.start_collared(**kw)
    finally:sys.settrace(None)
    require(records,'raw entering preprojection missing')
    # Last make_collared loop is the actual one returned by start_collared.
    d=records[-1];d['capture_count']=np.array(len(records))
    verify(d)
    return result,d
def verify(d):
    c,r,J,u,Ft,Jt=d['c'],d['r'],d['J'],d['u'],d['Ft'],d['Jt']
    W=collar_W(c);lump=lambda a,c0,w:a*(np.exp(-((c-c0)/w)**2)+np.exp(-((c+c0)/w)**2))
    b=W*lump(d['big'],3.6,2.)
    phi_p,phit_p=pulse_initial(c)
    q=W*lump(d['amp'],4.5,1.5)+phi_p+sum(J[i]*(d['o'][i]*(r[i]-r[i]**2/c)-r[i]**2*c*c/(2*R**3)+d['loc'][i]) for i in (0,1))
    v=W*lump(d['speed'],5.,1.5)+phit_p+sum(-u[i]*J[i]*d['o'][i]+Jt[i]*d['loc'][i]+u[i]*J[i]*d['locr'][i]+Ft[i]*(d['o'][i]*(1/r[i]-1/c)-c*c/(2*R**3)) for i in (0,1))
    errs=[np.max(abs(q-d['q'])),np.max(abs(v-d['T'])),np.max(abs(b-d['b'])),np.max(abs(d['xi']-np.r_[q,d['cc']]))]
    require(max(errs)<=RAW_REPLAY_CAP,'raw profile operand reconstruction')
    require(np.allclose(d['sd'],np.array([-.045*b,np.sqrt(2)+.035*b]),atol=RAW_REPLAY_CAP,rtol=0) and np.allclose(d['sdt'],np.array([.025*b,-.02*b]),atol=RAW_REPLAY_CAP,rtol=0),'raw S/D')
    # Exact analytic full, unprojected far profile at R: smooth collar and
    # compact pulse vanish, kink tail g=r_i-r_i²/r-r_i²*r²/(2R³).
    # q'=J r_i²(1/R²-R/R³); q''=-3 J r_i²/R³; q'''=6 J r_i²/R⁴.
    # Same tail derivative multiplied by Ft/r_i² for coordinate velocity.
    def jet(a):
        first=sum(a*(1/R**2-R/R**3));second=sum(-3*a/R**3);third=sum(6*a/R**4)
        return [float(first),float(second),float(third),float(third+2*second/R)]
    qj,vj=jet(J*r*r),jet(Ft)
    require(max(abs(qj[0]),abs(qj[3]),abs(vj[0]),abs(vj[3]))<=RAW_BEND_CAP,'raw bend or slope')
    require(np.max(r)+8*(R/len(c))<11.2,'raw packet local copy enters collar')
    return dict(capture_count=int(d['capture_count']),phi=qj,phi_t=vj,S=[0.]*4,D=[0.]*4,S_t=[0.]*4,D_t=[0.]*4,max_raw_sample_replay=float(max(errs)),raw_q_sha=sha_array(d['q']),raw_v_sha=sha_array(d['T']),entering_j=J.tolist(),entering_u=u.tolist(),entering_Ft=Ft.tolist())

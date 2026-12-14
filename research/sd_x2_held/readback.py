"""Post-run independent receipt reader. No imports from the simulation."""
import math as m,json,zipfile,hashlib
from pathlib import Path
d=json.load(open('receipt.json'))
rows=json.load(open('knots.json'))
dot=json.loads(zipfile.ZipFile('archive/SD-fixed-action-grid-readback.zip').read('action_grid.json'))
assert dot==json.load(open('archive/action_grid.json'))
assert abs(dot[4]['grid_host']['J']-d['J0'])<1e-7
weight=d['number']*8*m.pi/d['ruler']
def close(a,b,toy=False):
    if not abs(a-b)<=1e-10*abs(b)+(1e-12 if toy else 1e-20):raise ValueError((a,b))
def law(J,u):
    # Endpoint Hermite cardinal polynomials and independent Lagrange weights.
    E=W=G=P=0.
    for v in [.98,1.,1.02]:
        x,y=[j for j in [.98,1.,1.02] if j!=v]
        h=(u-x)*(u-y)/((v-x)*(v-y))
        dh=(2*u-x-y)/((v-x)*(v-y))
        pts=[z for z in rows if z['u']==v]
        a=max((z for z in pts if z['J']<=J),key=lambda z:z['J'])
        b=min((z for z in pts if z['J']>J),key=lambda z:z['J'])
        dx=b['J']-a['J']
        t=(J-a['J'])/dx
        g=1-t
        value=(g*g*((1+2*t)*a['E']+dx*t*a['w'])+t*t*((1+2*g)*b['E']-dx*g*b['w']))
        w=6*t*g*(b['E']-a['E'])/dx+g*(1-3*t)*a['w']+t*(3*t-2)*b['w']
        E+=value*h
        W+=w*h
        G+=value*dh
        P+=h*sum(f*(j['Ptotal']-j['P4']) for f,j in [(g,a),(t,b)])
    return E,W,G,P

for run in d['runs']:
    x=run['X2']
    N=len(x['steps'])
    red=mass=sent=stone_work=work=0.
    worst=0.
    for i,(tick,(q,n,time)) in enumerate(zip(x['steps'],x['cohorts'],strict=True)):
        mid=tick['mid']
        end=tick['end']
        a,H,f,pi,J=mid['y']
        u=m.exp(.08*f)
        E,w,G,P=law(J,u)
        close(E,mid['E'],True)
        close(w,mid['w'],True)
        close(2*u*G/E,mid['charge'],True)
        close(time,(i+.5)/N,True)
        close(q,a*m.sqrt(4*w*w-2*u),True)
        close(n*2*w,weight*P/N)
        close(end['y'][4]-tick['start']['y'][4],-P/w/N,True)
        close(mid['legs']['loss'],-P*weight)
        close(mid['legs']['gain'],P*weight)
        stone_work+=weight*G*.08*u*pi/N
        sent+=weight*P/N
        work+=3*a**3*H*mid['pressure']/N
        red+=mid['legs']['redshift']/N
        mass+=mid['legs']['hot_mass']/N
        ae,_,fe,_,_=end['y']
        me2=2*m.exp(.08*fe)
        births=x['cohorts'][:i+1]
        hot=m.fsum(nj*m.hypot(qj/ae,m.sqrt(me2)) for qj,nj,_ in births)
        trace=m.fsum(nj*me2/m.hypot(qj/ae,m.sqrt(me2)) for qj,nj,_ in births)
        close(hot,end['hot'])
        close(-.04*trace,end['legs']['hot_source'])
        close((hot-trace)/3,end['hot_pressure'])
        worst=max(worst,abs((end['energy']-d['initial_energy']+work)/d['initial_energy']))
    gate=2e-8 if N==128 else 1e-6
    if worst>gate or (N==128 and abs(hot-sent-mass-red)>sent*1e-6):raise ValueError(N)
    ref=run['reference'][-1]['reference']
    off=run['control']['summary']['endpoint']
    print(N,dict(total=worst,hot=(hot-sent-mass-red)/sent,
        stone_work=stone_work,stone_error_per_emitted=(end['stone']-weight*d['E0']-stone_work+sent)/sent,
        off_Pi_relative=(off[3]-ref[3])/ref[3],matched_max=max(v['max_rel'] for v in run['reference'])))

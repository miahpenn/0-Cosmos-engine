"""Closed local family patch. Hermite E(J) and linear P(J), quadratic in u."""
from pathlib import Path
import json,math
import numpy as np

def gate(test,label):
    if not test: raise ValueError(label)

rows=json.loads(Path(__file__).with_name('knots.json').read_text())
host=rows[0]
J0=host['J']
slices=[]
for u in (.98,1.,1.02):
    pts=sorted((x for x in rows if x['u']==u),key=lambda x:x['J'])
    gate(len(pts)==7 and all(x['residual']<1e-10 for x in pts),'HB')
    slices.append(pts)

def family(J,u):
    gate(.98<=u<=1.02,'u outside table')
    z=(u-1)*50
    E=w=power=Eu=0.
    for pts,h,dh in zip(slices,(z*(z-1)/2,1-z*z,z*(z+1)/2),(z-.5,-2*z,z+.5)):
        gate(pts[0]['J']<=J<=pts[-1]['J'],'action outside common branch')
        l,r=next((l,r) for l,r in zip(pts,pts[1:]) if l['J']<=J<=r['J'])
        d=r['J']-l['J']
        t=(J-l['J'])/d
        slope=(r['E']-l['E'])/d
        b=3*slope-2*l['w']-r['w']
        c=l['w']+r['w']-2*slope
        energy=l['E']+d*t*(l['w']+t*(b+t*c))
        E+=h*energy
        Eu+=50*dh*energy
        w+=h*(l['w']+t*(2*b+3*t*c))
        power+=h*(l['P']+t*(r['P']-l['P']))
    gate(min(E,w,power)>0 and math.isfinite(E+w+power+Eu),'family')
    return E,w,Eu,power

E0,w0,Eu0,P0=family(J0,1.)
ratio=2*Eu0/E0
if __name__=='__main__':print(host,ratio)
gate(.737<=ratio<=.740,'host charge')
gate(abs(w0-1.8995)<1e-12 and abs(P0/.000620-1)<.01,'host')

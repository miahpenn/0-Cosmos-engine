"""Wall operators for m centres on r in [0, 12], in exact fractions rounded once: `ex` and `closed` of the CB2 package's tests/ops.py, text unchanged."""
import numpy as np
from fractions import Fraction as F
R=12.
def ex(x):
    p=[F(-i,2) for i in(1,3,5,7)];pw=(0,2,3,4);a=[[t**k for t in p]+[x**k] for k in pw]
    for i in range(4):
        j=next(j for j in range(i,4) if a[j][i]);a[i],a[j]=a[j],a[i];y=a[i][i];a[i]=[v/y for v in a[i]]
        for j in range(4):
            if i!=j:y=a[j][i];a[j]=[u-y*v for u,v in zip(a[j],a[i])]
    return [float(z[-1]) for z in a]
def closed(m):
    h=R/m;r=(np.arange(m)+.5)*h;E=np.zeros((m+4,m));E[2:m+2]=np.eye(m);E[0,1]=E[1,0]=1
    E[m+2,-1:-5:-1]=ex(F(1,2));E[m+3,-1:-5:-1]=ex(F(3,2));a,b,c,d,e=(E[i:i+m] for i in range(5))
    D1=(a-8*b+8*d-e)/(12*h);D2=(-a+16*b-30*c+16*d-e)/(12*h*h);DA=D1.copy()
    for j in(m-2,m-1):
        for o,w in((1,8),(2,-1)):
            if j+o>=m:rg=r[j]+o*h;DA[j,-1:-5:-1]+=w/(12*h)*np.array(ex(F(2*(j+o-m)+1,2)))*((r[-1:-5:-1]/rg)**3-1)
    face=np.zeros(m);face[-4:]=np.array([-75.,441.,-1225.,3675.])/2816.
    return D1,D2,DA,face

"""Isolated weak clock-i system. No engine or evidence imports."""
from fractions import Fraction as F
from math import isfinite

def dot(x,y):
    return sum((a*b for a,b in zip(x,y,strict=True) if a and b),F(0))

def matvec(A,x):
    return [dot(row,x) for row in A]

def norm(A):
    return max(sum(map(abs,row)) for row in A)

def border(M,m,e):
    n=len(m)
    if len(M)!=n or len(e)!=n or any(len(row)!=n for row in M):
        raise ValueError('layout')
    return [list(row)+[-v] for row,v in zip(M,m)]+[list(e)+[F(0)]]

def inverse(A):
    # Exploratory binary64 approximation. Its quality is verified afterwards.
    n=len(A)
    a=[list(map(float,row))+[float(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        p=max(range(j,n),key=lambda i:abs(a[i][j]))
        a[j],a[p]=a[p],a[j]
        pivot=a[j][j]
        if not pivot or not isfinite(pivot):raise ValueError('no usable pivot')
        a[j]=[x/pivot for x in a[j]]
        for i in range(n):
            if i==j:continue
            f=a[i][j]
            if f:a[i]=[x-f*y for x,y in zip(a[i],a[j])]
    return [row[n:] for row in a]

def certify(W,T):
    # Unscaled original coordinates. Arithmetic from this point is rational.
    if len(T)!=len(W) or any(len(row)!=len(W) for row in T):raise ValueError('inverse layout')
    cols=list(zip(*W))
    eta=max(sum(abs(F(i==j)-dot(row,col)) for j,col in enumerate(cols))
            for i,row in enumerate(T))
    if eta>=1:raise ValueError('unverified inverse')
    return eta,norm(T)/(1-eta)

def candidate(M,m,e,pot,one):
    if any(type(x) not in (F,int) for row in [*M,m,e,pot,one] for x in row):
        raise TypeError('exact operator inputs required')
    if matvec(M,one)!=list(pot) or dot(e,one)!=1:
        raise ValueError('inconsistent constant mode')
    # Unknowns are the Hermite correction to unity and the constant rate.
    W=border(M,m,e)
    rhs=[-x for x in pot]+[F(0)]
    approx=inverse(W)
    T=[list(map(F,row)) for row in approx]
    eta,bound=certify(W,T)
    x=[F(sum(v*float(b) for v,b in zip(row,rhs,strict=True))) for row in approx]
    a=[F(float(t)+float(u)) for t,u in zip(one,x[:-1],strict=True)]
    x=a+[x[-1]]
    residual=matvec(W,x)
    residual[-1]-=1
    err=bound*max(map(abs,residual))
    return x,eta,bound,residual,err

"""Manufactured flat ball in y=r^2. Positive rational quadrature."""
from wall import F,dot,matvec

def rule():
    nodes=[F(k,1000) for k in (0,24,95,206,345,500,655,794,905,976,1000)]
    weights=[]
    for x in nodes:
        p=[F(1)]
        for y in nodes:
            if y==x:continue
            t=[F(0)]*(len(p)+1)
            for i,z in enumerate(p):
                t[i]-=y*z/(x-y)
                t[i+1]+=z/(x-y)
            p=t
        weights.append(sum(z/(i+1) for i,z in enumerate(p)))
    if min(weights)<=0:raise ValueError('quadrature positivity')
    for k in range(11):
        if dot(weights,[x**k for x in nodes])!=F(1,k+1):raise ValueError('moment')
    return tuple(zip(nodes,weights))

def mesh(n):
    ends=[F(i,n)**2 for i in range(n+1)]
    widths=[b-a for a,b in zip(ends,ends[1:])]
    scales=[widths[0]]+[min(a,b) for a,b in zip(widths,widths[1:])]+[widths[-1]]
    return ends,scales

def basis(t,h,l,r):
    v=(1-3*t*t+2*t**3,(t-2*t*t+t**3)*h/l,3*t*t-2*t**3,(-t*t+t**3)*h/r)
    d=((-6*t+6*t*t)/h,(1-4*t+3*t*t)/l,(6*t-6*t*t)/h,(-2*t+3*t*t)/r)
    return v,d

def phi(y):return 1+(1-y)**2/8

def assemble(n):
    ends,sc=mesh(n)
    N=2*(n+1)
    A,D=([[F(0)]*N for _ in range(N)] for _ in range(2))
    m=[F(0)]*N
    e=m.copy()
    e[-2]=F(1)
    quad=rule()
    for i in range(n):
        h=ends[i+1]-ends[i]
        for z,w in quad:
            r=(i+z)/n
            y=r*r
            mu=w*y/n
            v,d=basis((y-ends[i])/h,h,sc[i],sc[i+1])
            for u in range(4):
                k=2*i+u
                m[k]+=mu*v[u]
                for j in range(4):
                    b=2*i+j
                    part=mu*v[u]*v[j]/phi(y)
                    D[k][b]+=part
                    A[k][b]+=4*y*mu*d[u]*d[j]+(5*y-3)*part/2
    exact=[x for y,h in zip(ends,sc) for x in (phi(y),h*(y-1)/4)]
    return A,D,m,e,exact

def pivots(A):
    # Put wall value last. The zero mode has zero wall slope.
    perm=list(range(len(A)))
    perm[-1],perm[-2]=perm[-2],perm[-1]
    L=[[A[i][j] for j in perm] for i in perm]
    for k in range(len(A)-1):
        if L[k][k]==0:raise ValueError('early zero pivot')
        for i in range(k+1,len(A)):
            if not L[i][k]:continue
            f=L[i][k]/L[k][k]
            for j in range(k+1,len(A)):L[i][j]-=f*L[k][j]
    return [row[i] for i,row in enumerate(L)]

def lower(a,n,err):
    # Convex hull of cubic Bernstein controls, including coefficient error.
    ends,sc=mesh(n)
    bounds=[]
    for i in range(n):
        h=ends[i+1]-ends[i]
        l,r=h/(3*sc[i]),h/(3*sc[i+1])
        x,p,y,q=a[2*i:2*i+4]
        bounds.extend((x-err,x+l*p-(1+l)*err,y-r*q-(1+r)*err,y-err))
    return min(bounds)

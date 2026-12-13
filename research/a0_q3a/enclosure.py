"""Q3a mathematical kernel. No I/O, runtime approval, trajectory driver or admission."""
from dataclasses import dataclass
from fractions import Fraction as F

BITS=224
UNIT=1<<BITS
H,DR,PI,C=map(lambda s:F(float.fromhex(s)),(
    '0x1.999999999999ap-6','0x1.999999999999ap-5',
    '0x1.921fb54442d18p+1','0x1.6a09e667f3bcdp+0'))

@dataclass(frozen=True,slots=True)
class Box:
    # Raw endpoints denote integer multiples of 2**-224.
    lo:int
    hi:int
    def __post_init__(self):
        if type(self.lo)!=int or type(self.hi)!=int or self.lo>self.hi:
            raise ValueError('bad endpoints')
    @staticmethod
    def of(x):
        if isinstance(x,Box): return x
        if type(x) not in (int,float,F): raise TypeError('expected exact rational or binary64')
        p,q=x.as_integer_ratio()
        return Box((p*UNIT)//q,-((-p*UNIT)//q))
    def ends(self):return F(self.lo,UNIT),F(self.hi,UNIT)
    def hull(self,y):
        y=Box.of(y)
        return Box(min(self.lo,y.lo),max(self.hi,y.hi))
    def magnitude(self):return max(-self.lo,self.hi)
    def __neg__(self):return Box(-self.hi,-self.lo)
    def __add__(self,y):
        y=Box.of(y)
        return Box(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __sub__(self,y):return self+(-Box.of(y))
    def __rsub__(self,y):return Box.of(y)+(-self)
    def __mul__(self,y):
        if type(y)==int:
            a,b=self.lo*y,self.hi*y
            return Box(min(a,b),max(a,b))
        y=Box.of(y)
        v=(self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi)
        return Box(min(v)//UNIT,-((-max(v))//UNIT))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=Box.of(y)
        if y.lo<=0<=y.hi:raise ZeroDivisionError('divisor contains zero')
        pairs=[(x*UNIT,d) for x in (self.lo,self.hi) for d in (y.lo,y.hi)]
        return Box(min(n//d for n,d in pairs),max(-((-n)//d) for n,d in pairs))
    def __pow__(self,n):
        if n==3:
            return Box(self.lo**3//(UNIT**2),-((-self.hi**3)//(UNIT**2)))
        if n==2:
            lower=0 if self.lo<=0<=self.hi else min(self.lo**2,self.hi**2)
            return Box(lower//UNIT,-((-self.magnitude()**2)//UNIT))
        raise ValueError('only square and cube')

def check_j(j):
    if type(j)!=int or j<1:raise ValueError('face index')

def grid(j):
    check_j(j)
    return [Box.of((2*i+1)*DR/2) for i in range(j+3)]

def force(q,r,n):
    """Affine target on S and shifted g. Physical D is restored in the potential."""
    out=[[],[]]
    for i in range(n):
        s,g=q[0][i],q[1][i]
        d=g+Box.of(C)
        grad=(s+(s**3)/2+3*s*d**2/2,-d+3*s**2*d/2+(d**3)/2)
        for f in (0,1):
            z=r[i]*q[f][i]
            left=r[i-1]*q[f][i-1] if i else -z
            lap=(r[i+1]*q[f][i+1]-2*z+left)/(Box.of(DR)**2)/r[i]
            out[f].append(lap-grad[f])
    return out

def pack(j,t,q,p,a):
    return {(t,k,f,i):arr[f][i] for k,arr in [('q',q),('p',p),('a',a)]
            for f in (0,1) for i in range(j+1)}

def target(j,q,p,r):
    """One local mathematical comparison. No output is used as the next start."""
    a=force(q,r,j+2)
    h=Box.of(H)
    v=[[p[f][i]+h*a[f][i]/2 for i in range(j+2)] for f in (0,1)]
    end=[[q[f][i]+h*v[f][i] for i in range(j+2)] for f in (0,1)]
    b=force(end,r,j+1)
    w=[[v[f][i]+h*b[f][i]/2 for i in range(j+1)] for f in (0,1)]
    return pack(j,0,q,p,a)|pack(j,1,end,w,b)

def derivatives(j,z,r):
    """Assemble shared-coordinate gradients of G=C_step-R_step before taking norms."""
    h,d,pi,c=map(Box.of,(H,DR,PI,C))
    g={k:Box.of(0) for k in z}
    for i in range(j):
        x,y=[z[1,'q',f,i]-z[0,'q',f,i] for f in (0,1)]
        m=(z[1,'q',0,i]+z[0,'q',0,i])/2
        n=(z[1,'q',1,i]+z[0,'q',1,i])/2+c
        dm=((x**3+3*x*y**2)/4,(3*x**2*y+y**3)/4)
        dx=((3*m*x**2+6*n*x*y+3*m*y**2)/4,(3*n*x**2+6*m*x*y+3*n*y**2)/4)
        vol=4*pi*r[i]**2*d
        for t,s in enumerate((-1,1)):
            S,D=z[t,'q',0,i],z[t,'q',1,i]+c
            grad=(S+S**3/2+3*S*D**2/2,-D+3*S**2*D/2+D**3/2)
            for f in (0,1):
                g[t,'q',f,i]+=vol*(s*grad[f]+dm[f]/2+s*dx[f])
                g[t,'p',f,i]+=s*vol*z[t,'p',f,i]
                g[t,'a',f,i]-=s*h**2*vol*z[t,'a',f,i]/4
                k=2*s*(1 if i==j-1 else 2)*pi*r[i]*r[i+1]/d
                link=k*(z[t,'q',f,i]-z[t,'q',f,i+1])
                g[t,'q',f,i]+=link
                g[t,'q',f,i+1]-=link
    L=j-1
    for t,s in enumerate((-1,1)):
        for f in (0,1):
            jump=r[j]*z[t,'q',f,j]-r[L]*z[t,'q',f,L]
            v=r[j]*z[t,'p',f,j]+r[L]*z[t,'p',f,L]
            a=r[j]*z[t,'a',f,j]+r[L]*z[t,'a',f,L]
            for i,eta in [(L,-1),(j,1)]:
                b=2*pi*r[i]/d
                g[t,'q',f,i]+=2*s*pi*r[i]*z[t,'q',f,i]+eta*b*(-h*v/2+s*h**2*a/4)
                g[t,'p',f,i]-=h*b*jump/2
                g[t,'a',f,i]+=s*h**2*b*jump/4
    return g

def one(j,start,end):
    """Raw field pairs in q, full momentum pairs in p, stored total caches in a."""
    r=grid(j)
    def unpack(row,kind,width):
        data=row[kind]
        if len(data)!=2 or any(len(x)<width for x in data):raise ValueError('missing '+kind+' support')
        return [[Box.of(x)-(Box.of(C) if kind=='q' and f==1 else 0)
                 for x in data[f][:width]] for f in (0,1)]
    q=unpack(start,'q',j+3)
    p=unpack(start,'p',j+2)
    stored=pack(j,0,q,p,unpack(start,'a',j+1))|pack(j,1,*[unpack(end,k,j+1) for k in 'qpa'])
    ideal=target(j,q,p,r)
    box={k:v.hull(ideal[k]) for k,v in stored.items()}
    gradient=derivatives(j,box,r)
    parts={k:0 for k in 'qpa'}
    for k,v in stored.items():
        if k[0]==0 and k[1] in 'qp':continue  # identical by construction
        eps=(v-ideal[k]).magnitude()
        parts[k[1]]+=eps*gradient[k].magnitude()
    # Exact sum of nonnegative upper products, then one upward rounding.
    return F(-((-sum(parts.values()))//UNIT),UNIT)

def window_bound(j,rows):
    """Consecutive native boundaries, no file access. Never returns an acceptance decision."""
    if j not in (300,800):raise ValueError('unscored face')
    return _trace(j,rows)[0]

def _trace(j,rows):
    it=iter(rows)
    steps=[]
    total=F(0)
    for tick in range(10000,14001):
        item=next(it,None)
        if item is None or type(item[0])!=int or item[0]!=tick:raise ValueError('missing or unordered boundary')
        # A streaming provider may reuse buffers as soon as it yields the next row.
        current={k:tuple(tuple(line) for line in item[1][k]) for k in 'qpa'}
        if tick>10000:
            b=one(j,prev,current)
            steps.append(b)
            total+=b
        prev=current
    sentinel=object()
    if next(it,sentinel) is not sentinel:raise ValueError('extra boundary')
    return total,tuple(steps)

def compare(c,r,bound):
    """Interval geometry only. Preconditions and evidence eligibility are external."""
    if type(bound)!=F or bound<0:raise ValueError('nonnegative rational bound required')
    lo,hi=(c-r).ends()
    if -bound<=lo and hi<=bound:return 'CONTAINED'
    if lo>bound or hi< -bound:return 'DISJOINT'
    return 'OVERLAP'


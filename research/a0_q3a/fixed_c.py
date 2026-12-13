"""Exact C for rational manufactured rows. Input q contains raw S,D."""
from enclosure import PI,DR,H,C
from fractions import Fraction as F

def read(j,rows):
    r=[(2*i+1)*DR/2 for i in range(j+1)]
    def sample(row):
        s,d=[[F(x) for x in a] for a in row['q']]
        energy=sum(4*PI*r[i]**2*DR*(s[i]**2/2+s[i]**4/8+
            3*s[i]**2*d[i]**2/4+((d[i]-C)*(d[i]+C)+(C*C-2))**2/8)
            for i in range(j))
        flux=0
        for f in (0,1):
            q=[x-C if f else x for x in (d if f else s)]
            p=list(map(F,row['p'][f]))
            for i in range(j):
                energy+=2*PI*r[i]**2*DR*p[i]**2
                energy+=(1 if i==j-1 else 2)*PI*r[i]*r[i+1]*(q[i+1]-q[i])**2/DR
            storage=PI*sum(r[i]*q[i]**2 for i in (j-1,j))
            if f==0: Sface=storage
            energy+=storage
            flux+=2*PI/DR*(r[j]*q[j]-r[j-1]*q[j-1])*(r[j]*p[j]+r[j-1]*p[j-1])
        return energy,flux,Sface
    first,prev,_=sample(rows[0])
    trap=F(0)
    for row in rows[1:]:
        last,cur,face=sample(row)
        trap+=H*(prev+cur)/2
        prev=cur
    return last-first-trap, last-first,-trap,face

"""Exact R from stored accelerations and raw field differences."""
from fractions import Fraction as F
from enclosure import PI,DR,H,C

def read(j,rows):
    def radius(i):return DR*(F(1,2)+i)
    def volume(i):return 4*PI*DR*radius(i)**2
    def endpoint(row):
        z=F(0)
        for f in range(2):
            a=list(map(F,row['a'][f]))
            z+=sum(volume(i)*a[i]**2/8 for i in range(j))
            def u(i):return radius(i)*(F(row['q'][f][i])-f*C)
            z-=PI*(u(j)-u(j-1))*(radius(j-1)*a[j-1]+radius(j)*a[j])/(2*DR)
        return z
    delta=H**2*(endpoint(rows[-1])-endpoint(rows[0]))
    cubic=F(0)
    for start,end in zip(rows,rows[1:]):
        for i in range(j):
            s,d=[F(line[i]) for line in start['q']]
            S,D=[F(line[i]) for line in end['q']]
            m,n=(S+s)/2,(D+d)/2
            x,y=S-s,D-d
            cubic-=volume(i)*(m*x**3+3*n*x*x*y+3*m*x*y*y+n*y**3)/4
    return delta+cubic,delta,cubic

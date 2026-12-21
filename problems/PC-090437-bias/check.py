"""All comparisons in the entropy estimate are rational."""
from fractions import Fraction as F
from math import comb
t,w,v=F(84,100),F(609,1000),F(38,100)
lo,hi=F(693147,10**6),F(693148,10**6)
s=sum(2*F(1,3)**(2*j+1)/(2*j+1) for j in range(9))
assert lo < s and s+2*F(1,3)**19/(19*(1-F(1,9)))<hi

def bern(poly,N):
    return [sum(poly[j]*F(comb(i,j),comb(N,j)) for j in range(min(len(poly),i+1)))
            for i in range(N+1)]

def times(poly,r):
    return [a-r*b for a,b in zip(poly+[0],[0]+poly)]

lower=[1/(hi*(2*j+1)*(2*j+2)) for j in range(48)]
lower[0]-=w
g=times(lower,t*t)
g[0]-=v*(1-t*t)
margin=min(bern(g,128))
print('Lower quadrature margin',float(margin))
assert margin>0
upper=[1/(lo*(2*j+1)*(2*j+2)) for j in range(32)]
upper.append(1-sum(upper))
assert min(upper)>0
N=384
a=bern(times(upper,t),N)
b=bern([1,-t],N)
C=F(892,1000)
z,i,j=min((w*b[i]*b[j]+v*(1-t)**2-C*a[i]*a[j],i,j)for i in range(N+1) for j in range(i+1))
print('Bivariate margin',float(z),'at',i,j)
assert z>0
print('Deficit cap', (1-C)/4)

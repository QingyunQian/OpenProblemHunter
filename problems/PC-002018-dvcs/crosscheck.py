"""Independent Gegenbauer recurrence and explicit finite adversarial examples."""
from fractions import Fraction as F
from spin import c,widths
from math import sqrt
def integrate(n):
    if n%2:return F(0)
    return F(4,(n+1)*(n+3))
prev=[]
now=[F(1)]
count=0
for n in range(102):
    if n%2:
        for k in range(1,102,2):
            assert sum(z*integrate(i+k) for i,z in enumerate(now))==c(k,n)
            count+=1
    nxt=[F(0)]+[F(2*n+3,n+1)*z for z in now]
    for i,z in enumerate(prev):nxt[i]-=F(n+2,n+1)*z
    prev,now=now,nxt
print('independent rational projections',count,'PASS')
count=0
for k in range(3,102,2):
    a,b=c(k,1),c(k,3)
    for rho in (F(1,100),F(1,10),F(1,2)):
        for i,u in enumerate((b,a)):
            # Unscaled witness points. Exactly null data before normalization.
            ey=-u*F(1,10000);em=F(1,10000)
            tail={j:rho*rho*F(5,j)**6*(c(k,j)-u) for j in range(5,102,2)}
            cost=10000*(ey*ey+em*em)+sum(z*z*F(j,5)**6/rho**2 for j,z in tail.items())
            s=-ey-sum(tail.values())
            t=-em-sum(c(k,j)*z for j,z in tail.items())
            x=(t-b*s)/(a-b)
            y=(a*s-t)/(a-b)
            assert a*x+b*y==t and x+y==s
            assert [x,y][i]**2/cost==widths(k,rho)[i][0]
            count+=1
print('exact zero-data sharpness witnesses for cutoff 101',count,'PASS')

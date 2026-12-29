"""Ward identity, trace reversal and projected response examples."""
from fractions import Fraction as F
from itertools import product

sgn=(-1,1,1,1)
def dot(a,b):
    return sum(c*x*y for c,x,y in zip(sgn,a,b))
def eu(a,b):
    return sum(x*y for x,y in zip(a,b))
def samples(m):
    for i,j in product(range(-2,3),repeat=2):
        if m:
            x,y=F(i,6),F(j,6)
            den=1-x*x-y*y
            yield ((2-den)/den,2*x/den,2*y/den,F(0))
        else:
            t=F(i,3)
            yield (F(j+3),F(j+3)*(1-t*t)/(1+t*t),
                   F(j+3)*2*t/(1+t*t),F(0))
checks=0
for m in [0,1]:
    for a,q,sign in product(samples(m),samples(m),[1,-1]):
        b=[sign*t for t in q]
        assert dot(a,a)==dot(b,b)==-m*m
        k=[x+y for x,y in zip(a,b)]
        xi=F(3,17)
        def stress(i,j):
            eta=sgn[i] if i==j else 0
            return (-(a[i]*b[j]+a[j]*b[i])/2+
                    eta*(dot(a,b)-m*m)/2+xi*(k[i]*k[j]-eta*dot(k,k)))
        trace=sum(sgn[i]*stress(i,i) for i in range(4))
        for j in range(4):
            assert sum(sgn[i]*k[i]*stress(i,j) for i in range(4))==0
            eta=sgn[j]
            assert stress(j,j)-eta*trace/2==(-a[j]*b[j]+F(eta*m*m,2)+
                    xi*(k[j]**2+eta*dot(k,k)/2))
        wedge=eu(a,a)*eu(b,b)-eu(a,b)**2
        assert wedge <= 2*a[0]*q[0]*abs(dot(k,k))
        assert m*m*eu(k,k) <= 2*(a[0]+q[0])**2*abs(dot(k,k))
        checks+=1
print("PASS",checks,"signed shell pairs with exact rational arithmetic")

def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import log, exp, factorial, sqrt, fsum, lgamma
def leverage(j,D):
    # Gram-Schmidt for P(m) times the Poisson amplitude. The common normalization cancels.
    m=2*j+1
    w=[F(1)]
    for i in range(1,m):
        w.append(w[-1]*F((2*j+1)**2,4*(j*j+i)))
    diag=[F(0)]*m
    basis=[]
    def dot(u,v):
        return sum(a*b*c for a,b,c in zip(u,v,w))
    for k in range(D+1):
        u=[F((i-j)**k) for i in range(m)]
        for v,norm in basis:
            z=dot(u,v)/norm
            u=[a-z*b for a,b in zip(u,v)]
        norm=dot(u,u)
        check(norm>0)
        basis.append((u,norm))
        diag=[a+b*b*c/norm for a,b,c in zip(diag,u,w)]
    check(sum(diag)==D+1 and max(diag)<=1)
    return max(diag)
for j in (8,16,32,48):
    h=leverage(j,4)
    check(h*(1+j)<100)
    print('block',j,'max leverage x 10^6 (floor)',int(h*10**6))
for R in (16,32,64,128,256):
    # Exact sum over differences of squares of one-dimensional sums
    a=sum(F(1,j*j) for j in range(1,4*R+2))
    b=sum(F(1,j*j) for j in range(1,R//8+1))
    cost=a*a-b*b
    check(cost*R<=32)
    print('scale',R,'R times squared-cost proxy x 1000 (floor)',int(cost*1000*R))
# Fourth-order cancellation in the univariate uniform MGF
check(F(3,6)==F(1,2) and F(9,120)-F(1,8)==-F(1,20))
for j in (15,100,500):
    c=j+0.5
    for x in (c-2,c+2):
        for m in (j*j,j*j+j,j*j+2*j):
            u=(m-j*j-j)*log(x/c)
            poly=fsum(u**n/factorial(n) for n in range(38))
            exact=exp(-x*x/2+m*log(x)-lgamma(m+1)/2)
            approx=exp(-c*c/2+m*log(c)-lgamma(m+1)/2+(c*c-x*x)/2+(j*j+j)*log(x/c))*poly
            check(abs(exact-approx)<1e-8)
print('kernel factorization and fourth coefficient OK')

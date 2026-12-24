def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import exp,factorial
# Exact modular test of both Krylov factors, lambda=1, u_j=j/M, i represented mod 1009.
p=1009
I=next(x for x in range(p) if x*x%p==p-1)
def full(a):
    a=[r[:] for r in a]
    for j in range(len(a)):
        k=next((x for x in range(j,len(a)) if a[x][j]%p),None)
        if k is None:return False
        a[j],a[k]=a[k],a[j]
        for k in range(j+1,len(a)):
            q=a[k][j]*pow(a[j][j],-1,p)%p
            a[k]=[(b-q*c)%p for b,c in zip(a[k],a[j])]
    return True
for m in range(2,16):
    for step in (1,-1):
        a=[[1]*m if step==1 else [1]+[0]*(m-1)]
        for k in range(m-1):
            y=a[-1]
            a.append([((-3*pow(2,-1,p)-I*j*pow(m,-1,p))*y[j]-y[(j+step)%m])%p for j in range(m)])
        check(full(a))
print("28 exact modular Krylov ranks passed")
for mu in [1,5,10]:
    M=next(j for j in range(1,100) if 2*(1-exp(-mu)*sum(mu**i/factorial(i) for i in range(j)))<=1e-6)
    print("mean",mu,"counter for 1e-6",M)

from math import exp,sqrt
for K in (2,4,8,12,16):
    C=[]
    for s in (-1,1):
        v=[exp(-.5)]
        for k in range(1,K+1): v.append(v[-1]*s*1j/sqrt(k))
        norm=sum(abs(x)**2 for x in v)
        C.append([x/sqrt(norm) for x in v])
    n=sum(k*abs(x)**2 for v in C for k,x in enumerate(v))/2
    b=sum(sqrt(k)*v[k-1].conjugate()*v[k] for v in C for k in range(1,len(v)))/2
    tail=1-norm
    # Mean of Poisson(1) in the discarded sector is P(X>=K).
    missed=tail+norm*abs(C[0][-1])**2
    if abs(1-n)>missed+1e-13 or abs(b)>1e-13: raise ArithmeticError
    print(K,"loss",16-abs(1+b)**2,"total",round(n+1+2*b.real,12),"upper error","%.3g"%(missed+2e-14))
# Projected dynamics for a constant residual force of magnitude one,
# exact K+1 coupling omitted. The K-shell amplitude is <= t^K/sqrt(K!)
# times exp(t^2/2) by bounding the Dyson series with exp[t(a+a*)].
from math import factorial
for K in (3,7,12):
    def rhs(v):
        return [(sqrt(i)*v[i-1] if i else 0)-(sqrt(i+1)*v[i+1] if i<K else 0) for i in range(K+1)]
    def step(v,u,h): return [x+h*y for x,y in zip(v,u)]
    h=.0005
    v=[1.]+[0.]*K
    for _ in range(2000):
        k=rhs(v)
        l=rhs(step(v,k,h/2))
        m=rhs(step(v,l,h/2))
        t=rhs(step(v,m,h))
        v=[x+h*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(v,k,l,m,t)]
    R=exp(.5)/sqrt(factorial(K+1))
    W=R*(sqrt(K+2)+1/(K+2))
    n=sum(i*x*x for i,x in enumerate(v))
    bound=(2*sqrt(n)+W)*W
    if abs(n-1)>bound+1e-10: raise ArithmeticError
    print("evolution",K,n,"residual-only bound",bound)

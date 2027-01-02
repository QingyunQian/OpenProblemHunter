from math import exp, log, log1p, expm1
from scipy.optimize import brentq
def pieces(t,tau,d,q):
    # E[ X(0) X(t) ] with common constant suppressed
    m=int(t//d)
    y=q*exp(-d/tau)
    z=exp(-t/tau)/(1-y)
    z+=sum(q**j*exp((j*d-t)/tau) for j in range(1,m+1))
    z+=q**(m+1)*exp((t-(m+1)*d)/tau)/(1-y)
    return z*(1-y)/(1+y)
def first(tau,d,q):
    level=exp(-1)
    for m in range(10000):
        a,b=m*d,(m+1)*d
        f=lambda x: pieces(x,tau,d,q)-level
        # Check interior minimum as well as endpoints.
        u=pieces(a,tau,d,q)
        v=pieces(b,tau,d,q)
        x=exp(-d/tau)
        A=(u-v*x)/(1-x*x)
        B=(v-u*x)*x/(1-x*x)
        tests=[]
        if A>0 and B>0:
            t=a+tau/2*log(A/B)
            if a<t<b: tests.append(t)
        tests.append(b)
        for t in tests:
            if f(t)<=0: return brentq(f,a,t)
    raise RuntimeError
for tau,d,q in [(60,100,0),(60,100,-.6),(60,100,.6),(180,100,-.6),(180,100,.6),(60,400,.6),(60,40,.85)]:
    h=first(tau,d,q)
    def direct(t):
        return sum(q**abs(j)*exp(-abs(t-j*d)/tau) for j in range(-500,501))
    assert abs(direct(h)/direct(0)-exp(-1))<1e-10
    assert min(pieces(h*i/2048,tau,d,q) for i in range(2048))>exp(-1)
    # Example inner profile c=c0*(1+s/H), outer uniform c=650 km/s
    H=200000
    print('tau,d,q',tau,d,q,'crossing(s) %.6f inner(Mm) %.6f outer(Mm) %.6f'%
          (h,H*expm1(800*h/H)/1000,.65*h))

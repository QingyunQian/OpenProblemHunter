"""Test the finite-time counting identity on a telegraph file at g=0.
No kinetic discretization is needed for this test. Velocities have magnitudes
1 and 3 with equally likely signs. Also integrate the two diffusive limits."""
from math import cosh,exp,log,log1p,pi,sqrt,erfc,fsum,ceil
from collections import defaultdict
v=(-3.,-1.,1.,3.)
a,r=.7,1.3
b=1/r+a
def add(law,dx,p):
    out=defaultdict(float)
    for k,z in law.items():
        out[k]+=z*(1-p)
        out[k+dx]+=z*p
    return out
def prob(q,t,i):
    return sum((i-.5)/r+t*x>q for x in v)/4
def tail(k,t):
    # Difference counts with independent Bernoulli trials
    q=a*(k-.5)
    n=ceil(r*(3*t+abs(q)))+3
    law={0:1.}
    for j in range(1-n,n+1):
        p=prob(q,t,j)
        if j<=0:law=add(law,1,p)
        else:law=add(law,-1,1-p)
    return fsum(z for m,z in law.items() if m>=k)
def test(t,l):
    n=ceil(3*t/b)+4
    T=[tail(j,t) for j in range(-n,n+2)]
    assert abs(T[0]-1)<1.e-12 and abs(T[-1])<1.e-12
    pk=[p-q for p,q in zip(T,T[1:])]
    assert min(pk)>-1.e-11
    assert max(abs(x-y) for x,y in zip(pk,pk[::-1]))<1.e-10
    val=log(fsum(x*exp(l*j) for j,x in zip(range(-n,n+1),pk)))
    k=l/(1+a*r)
    h=2*(cosh(k)-1)
    limit=r*t*(log1p(h/4)+2*log1p(3*h/16))
    print('rank test',t,l,'ok' if abs(val-limit)<5*abs(l) else 'failed')
    assert abs(val-limit)<5*abs(l)
def integrate(f):
    dx=.002
    return fsum(f(i*dx) for i in range(1,16000))*dx+dx*f(0)/2
for t in [1.04,3.17,7.13,12.1]:
    for l in [.5,1.]:
        test(t,l)
for name,vel in [('mixed',(1,3)),('single',(sqrt(5),))]:
    def par(x):
        p=sum(erfc(x/(sqrt(2)*w)) for w in vel)/(2*len(vel))
        return p*(1-p)
    var=2*integrate(par)
    exact=sum(sqrt(x*x+y*y) for x in vel for y in vel)/(sqrt(2*pi)*len(vel)**2)
    print(name,'variance within tolerance',abs(var-exact)<1e-10)
    assert abs(var-exact)<1e-10
print('PASS')

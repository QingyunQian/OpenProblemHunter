"""Equal serial lengths, one hardest slice, other deficits from inverse CDF."""
from math import gamma,log,pi,sqrt
import numpy as np
from scipy.integrate import quad
n=.41
u=1/n
b=u-.5
a=.74
c=sqrt(pi)*gamma(u-.5)/gamma(u)
for x in (.0001,.1,1):
    t=quad(lambda z:(x+z*z)**(-u),0,np.inf,epsabs=1e-9)[0]*2
    assert abs(t/(c*x**(-b))-1)<1e-7
print('homogeneous exponent, front exponent, crossover power',b,b-a,1/a)
d=10.**(-np.arange(2.,10.))
def report(t):
    print(np.round(np.diff(np.log10(t)),5))
def avg(x):
    return a*x**(a-b)*quad(lambda t:t**(a-1)*(1-t)**(b-a-1),0,1/(1+x))[0]
I=np.array([avg(x) for x in d])
print('continuum');report(I)
for N in (64,4096,262144):
    z=(np.arange(N)/N)**(1/a)
    weights=np.array([(z+x)**(-b) for x in d])
    T=weights.mean(axis=1)
    assert np.all(T>=I*(1-2e-7)) and np.all(T<=(I+d**(-b)/N)*(1+2e-7))
    print(N,'regular quantiles');report(T)
    t=(N-1)*I/N+d**(-b)/N
    print(N,'one critical slice, expected');report(t)
# Ensemble response after local sharp completion. Thresholds are shifted uniformly.
N=4096
z=(np.arange(N)/N)**(1/a)
for d0 in (.001,.0005):
    ds=d0+np.linspace(-.0007,.0007,401)
    passage=[np.mean((z+x)**-b) if x>0 else np.inf for x in ds]
    weights=(ds>0)*((.2+d0-.144)**u)
    order=np.argsort(passage)
    normalized=np.cumsum(weights[order]>0)/np.count_nonzero(weights)
    print('offset, mobile fraction, 90% time in scaled units',d0,np.mean(ds>0),np.array(passage)[order][np.searchsorted(normalized,.90)])

for beta in (b,b-a):
    h=np.array([1e-6,1e-10,1e-14])
    width=0.0014
    E=(h**(1-beta)-(h+width)**(1-beta))/(width*(beta-1))
    q=(h+.1*width)**(-beta)
    print('uniform edge, beta, successive mean exponents, 90% exponents',beta,-np.diff(np.log(E))/np.diff(np.log(h)),-np.diff(np.log(q))/np.diff(np.log(h)))
    assert abs((np.log10(E[-1]/E[-2])/4)-(beta-1))<.01
    assert q[-1]/q[-2]<1.00001

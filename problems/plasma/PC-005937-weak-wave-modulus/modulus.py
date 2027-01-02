"""Normal-mixture benchmark and check with independent Gaussian endpoint pairs."""
import numpy as np
from scipy.special import erfc
from scipy.integrate import quad
from math import sqrt, cos, pi, prod
def avg(f):
    return 2/pi*quad(lambda a:f(1+3*cos(2*a)/7),0,pi/2,epsabs=1e-30)[0]
for j in (2,4,6,8,10,12):
    print("moment",j,avg(lambda v:v**(j//2))*prod(range(1,j,2)))
for z in [3,4,5,6,8]:
    print("two sided",z,"mixture, normal",avg(lambda v:erfc(z/sqrt(2*v))),erfc(z/sqrt(2)))
rng=np.random.default_rng(5937)
for r in (.125,.03125,.0078125,.001953125):
    var=r**1.5*np.array([1,2.5])
    stats=[]
    for i in range(48):
        g=rng.standard_normal((2,65536,2))
        d=g[0]*np.sqrt(var)/2
        b=g[1]*np.sqrt(1-var/4)
        x=np.linalg.norm(b+d,axis=1)-np.linalg.norm(b-d,axis=1)
        stats.append([np.mean(x*x)/r**1.5,np.mean(x**4)/np.mean(x*x)**2])
    print("r",r,"variance/r^1.5 and flatness",np.mean(stats,axis=0),"SE",np.std(stats,axis=0,ddof=1)/np.sqrt(len(stats)))

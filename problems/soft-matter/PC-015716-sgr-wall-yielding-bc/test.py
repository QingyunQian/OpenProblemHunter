import numpy as np
from scipy.special import dawsn
from scipy.integrate import quad
from scipy.optimize import brentq
def yield_point(x):
 def J(n):
    def F(u):
        l=u**(1/(1-x))
        return (l**n*np.exp(-l*l/2)*(l/(np.sqrt(2*x)*dawsn(l/np.sqrt(2*x))))**x)/(1-x)
    return quad(F,0,12**(1-x),epsabs=1.e-10)[0]
 return J(1)/J(0)
s=yield_point(.30)*.0028/.00308
for x in [.30,.31,.35,.4,.5]:
 print(x,yield_point(x),s)
print(brentq(lambda x:yield_point(x)-s,.30,.5))

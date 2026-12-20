"""Optional comparison with finite ODEs. Needs SciPy and NumPy."""
import math, cmath
from fractions import Fraction as F
from verify import coeff,row
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import gamma,rgamma
def approx(a,x,K):
    z=0.
    amp=1
    for m in range(5):
        if m:
            amp*=(gamma(1+m/float(a))*rgamma(1-(m-1)/float(a)))**2
        d=float(2*m*m/a)
        if d>K:break
        v,c=coeff(a,m,math.floor(K-d))
        z+= 2*amp*x**(-d)*(cmath.exp(1j*m*x)*sum(float(r)*(1j/x)**j for j,r in enumerate(c))).real
    return z-2
def ode(a,R):
    n=np.arange(R+1)
    H=np.zeros((R+1,R+1))
    w=np.ones(R+1)
    for k in range(1,R+1):
        for j,b in row(a,k).items():
            if j<=R:H[k,j]=float(b)
        w[k]=w[k-1]*float((k-1-a)/(k+a))
    H[R,R]=float(-R*R/a-R)
    start=0.5
    term=w.astype(complex)
    init=term.copy()
    for j in range(1,55):
        term=np.linalg.solve(j*np.eye(len(n))-H,1j*start*n*term)
        init+=term
    assert max(abs(term))<1.e-16
    times=[50,100,200]
    sol=solve_ivp(lambda t,v:1j*n*v+(H@v)/t,(start,times[-1]),init,
                  method='DOP853',rtol=2.e-12,atol=2.e-14,t_eval=times)
    assert sol.success
    return 2*sol.y[1:].real.sum(axis=0)
for a in (F(2,3),F(8,5),F(37,10),F(25,4)):
    v,w=ode(a,18),ode(a,32)
    for i,x in enumerate([50,100,200]):
        print(2*a,x,'%.11g'%w[i],*('%.3e'%u for u in
               [abs(w[i]-v[i]),abs(w[i]-approx(a,x,2)),abs(w[i]-approx(a,x,6))]),flush=True)

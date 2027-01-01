"""Closed-form and direct integration checks for the two layers, no data fit."""
from math import exp, log, isclose
f,G,R,delta=.02,10.,.01,.001
def creep(a):
    # Integrate dx/rate on the common pre-peak branch with Simpson quadrature
    N=200000
    def integrand(x):
        return 1/((1+(1-a)*x)*(delta+2*a*(1-x)))
    tau=sum((1 if j in (0,N) else 2 if j%2==0 else 4)*integrand(j/N)
            for j in range(N+1))/(3*N)
    exact=log(2)/delta if a==0 else .5*log((2+delta)/delta)
    assert isclose(tau,exact,rel_tol=2e-9)
    print("age",a,"creep time to strain 1",round(tau,7))
creep(0)
creep(1)
w=G*R/(G+2)
print("old jump factor",1+2*f/delta,"prepeak bound",w)
# Start at e=1 with a conservative excess w. Step to arrest of the thick layer.
sigma=3+w
e=1.
dt=1.e-5
for j in range(100000):
    v=max(0,sigma-3)
    sigma+=G*dt*(R-f*(sigma-1)-(1-f)*v)
    e+=dt*v
    if sigma<3: break
print("bulk arrest time after peak",(j+1)*dt,"arrest strain",e)
assert e<1.02 and sigma<3 and (j+1)*dt<.03
print("limiting stress",1+R/f,"half drop time",log(2)/(G*f))

"""X is gyro-scale velocity in Alfven units, fixed perpendicular-speed bin."""
from math import sqrt,exp
import numpy as np
from scipy.optimize import linprog
def bounds(beta,s,mu,c):
    m=s*s
    k=mu*m
    a=.34*sqrt(beta)
    w=(c*m-k)/(c*c-m)
    r=(w+sqrt(w*w+4*w*c))/2
    p=(m-r*r)/(c*c-r*r)
    assert abs(p*c**3+(1-p)*r**3-k)<1e-14
    def g(x):return x**3*exp(-a/x) if x>0 else 0.
    lo=exp(-a/mu)
    hi=(p*g(c)+(1-p)*g(r))/k
    # Independent discrete moment LP. Include analytic support points and random mixtures' grid.
    x=np.unique(np.r_[0.,r,mu,np.linspace(0,c,321)])
    f=np.array([g(u) for u in x])/k
    for sign,h in [(1,lo),(-1,hi)]:
        res=linprog(sign*f,A_eq=np.vstack([np.ones_like(x),x*x/m,x**3/k]),b_eq=np.ones(3))
        assert res.success and abs(sign*res.fun-h)<1e-7
    print("beta s mu cap",beta,s,mu,c,"extremal r,p",round(r,7),round(p,7),
          "activation",round(lo,7),round(hi,7),"minimum enhancement %.3g"%(mu/s*exp(a/s)*lo))
for beta in [.01,.04,.09]:
    for mu in [.012,.025,.04]:
        bounds(beta,.005,mu,.05)
for h in (0.,1/6,1/3):
    print('exponent',h,'activation vs range extension',
          [exp(-.068/.04*R**h) for R in (1.,10.,100.)])

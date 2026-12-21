import numpy as np
from scipy.optimize import minimize
from scipy.optimize import brentq
p=np.array([.6,.3,.1])
q=p[::-1]
for s in (.51,.6,.8,.95,1.):
    a=brentq(lambda a:np.minimum(p,a*q).sum()-s,1,8) if s<1 else 8
    x=np.minimum(p,a*q)
    ans=sum(np.sqrt(x*x[::-1]))/s
    f=lambda z:-sum(np.sqrt(z[:3]*z[3:]))/s
    r=minimize(f,s*np.r_[p,q],bounds=[(1e-9,h) for h in np.r_[p,q]],constraints={'type':'eq','fun':lambda z:[sum(z[:3])-s,sum(z[3:])-s]},tol=1e-12)
    print(s,ans,-r.fun)
    assert abs(ans+r.fun)<1e-7
    if s==.8:assert abs(ans-.875)<1e-9

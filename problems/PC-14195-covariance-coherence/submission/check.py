from math import exp,factorial,sqrt
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import cosm
t=1.4
d=40
a=np.diag(np.sqrt(np.arange(1,d)),1)
B=cosm(t*(a-a.T)/(1j*sqrt(2))).real
b=np.array([exp(-t*t/4)*(t/sqrt(2))**n/sqrt(factorial(n)) if n%2==0 else 0 for n in range(d)])
assert np.max(abs(B[:,0]-b))<1e-10
K=sqrt(sum(b[n]**2/n for n in range(4,d)))
assert b[0]-2*K*sqrt(.01)-(1+b[0]+2*b[2])*.01>.5
for v in (.1,.01,.001,-.001):
    w=np.zeros(d)
    w[0]=1
    w[4:]=v*b[4:]/np.arange(4,d)/K
    def f(u):
        w[2]=u
        return w@a@a@w
    assert abs(f(brentq(f,-.2,.2)))<1e-10
    w/=np.linalg.norm(w)
    mu=np.linalg.norm(a@w)**2
    ratio=(w@B@w-b[0])/sqrt(mu)
    print(mu,ratio,2*K)
    assert abs(ratio)<=2*K+(1+b[0]+2*b[2])*sqrt(mu)

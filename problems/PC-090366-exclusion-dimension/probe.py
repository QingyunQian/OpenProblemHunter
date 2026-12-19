"""Check the earlier-time probe and an alternating preparation.
This finite test uses NumPy and SciPy, independently of check.py.
"""
import numpy as np
from itertools import combinations
from scipy.linalg import expm
for n in [6,8,10]:
    states=[tuple(int(i in s) for i in range(n)) for s in combinations(range(n),n//2)]
    where={s:i for i,s in enumerate(states)}
    X=np.array(states)
    Q=np.zeros((len(X),len(X)))
    for i,v in enumerate(states):
        for j in range(n):
            u=list(v)
            u[j],u[j-1]=u[j-1],u[j]
            Q[i,where[tuple(u)]]+=1
            Q[i,i]-=1
    if np.max(abs(Q-Q.T)) or np.any(Q.sum(axis=1)):raise ArithmeticError
    pi=np.ones(len(X))/len(X)
    p=np.exp(.85*(X@((-1.)**np.arange(n))))
    p/=p.sum()
    if max(abs(p@X-.5))>.25:raise ArithmeticError("initial bounds")
    t=.36/(4*np.sin(np.pi/n)**2)
    t0=.82*t
    v=np.exp(1j*(X[:,:n//2]-.5).sum(axis=1)*3/np.sqrt(n))
    predicted=expm(-(t-t0)*Q)@v
    f=np.exp(2j*np.pi*np.arange(n)/n)
    y=expm(t*Q)
    d=[z@y@predicted for z in (pi,p)]
    inv=max(abs(z@y@predicted-z@expm(t0*Q)@v) for z in (pi,p))
    low=abs((pi-p)@y@X@f)
    if inv>1.e-10 or low>1.e-10 or abs(d[0]-d[1])<1.e-6:raise ArithmeticError
    print("L",n,"Fourier mean discrepancy %.2e, probe difference %.7f, inversion error %.2e"%(low,abs(d[0]-d[1]),inv))

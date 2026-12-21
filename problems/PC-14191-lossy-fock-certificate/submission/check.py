import numpy as np
from scipy.optimize import linprog
a,b=.2,.6
h=(1-b*b)/(1-a*a)
d=b-1+h*(1-a)
n=np.arange(50)
M=np.array([n*0+1,a**n,b**n])
rng=np.random.default_rng(14191)
for k in range(25):
    p=np.r_[.08,.87,.05,np.zeros(47)] if k==0 else rng.dirichlet(np.r_[2,5,2,np.full(47,.03)])
    u,A,B=M@p
    f=max(0,(B-1+h*(1-A))/d)
    lp=linprog(1.*(n==1),A_eq=M,b_eq=[1,A,B])
    assert lp.success and abs(lp.fun-f)<1e-6
    if k==0:
        print(A,B,f,f-.003*(1+h)/d,3*np.sqrt(3)/(4*np.e))
        assert f-.003*(1+h)/d>.83

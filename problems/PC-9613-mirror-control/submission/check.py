import numpy as np
from scipy.optimize import linprog
for n in (120,720,4096):
    x=(np.arange(n)+.5)*np.pi/n
    r=linprog(2*x*np.sin(x)*np.pi/n,A_eq=np.array([np.sin(x),np.cos(x)])*np.pi/n,b_eq=[1,0],bounds=(0,1))
    exact=2*(np.pi-np.pi/np.sqrt(3))
    print(n,r.fun,exact,r.eqlin.marginals)
    assert abs(r.fun-exact)<.0001

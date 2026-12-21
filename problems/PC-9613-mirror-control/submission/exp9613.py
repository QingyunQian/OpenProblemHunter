import numpy as np
from scipy.optimize import linprog
for n in (120,720,4096):
 x=(np.arange(n)+.5)*np.pi/n
 r=linprog(2*x*np.sin(x)*np.pi/n,A_eq=np.array([np.sin(x),np.cos(x)])*np.pi/n,b_eq=[1,0],bounds=(0,1))
 print(n,r.fun,r.eqlin.marginals,x[np.where(np.diff(r.x>.5))])

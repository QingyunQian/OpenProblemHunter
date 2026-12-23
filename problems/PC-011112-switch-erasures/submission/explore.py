import numpy as np
from scipy.optimize import minimize
def f(w,e):
 p,x=w;m=2*p-1;r=np.sqrt(4*p*(1-p)*(1-x*x));b=1-e
 first=.5+e/2*(e+b*p)
 S=2*b*b+2*e*b*m+e*e*(np.hypot(r,1+x+2*b*m/e)+np.hypot(r,1-x))
 return first+.5+S/8
for e in (.90,.91,.92,.93,.94,.95,.96,.97,1):
 w=minimize(lambda w:-f(w,e),[.58,0],bounds=[(.5,1),(-1,1)]).x
 print(e,w,f(w,e),f([.5,0],e))

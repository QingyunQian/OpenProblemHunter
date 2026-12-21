from scipy.optimize import differential_evolution,brentq
import numpy as np
def val(w,e,p,v,h=1):
 x,y=w
 q=p*v;t=1-2*p;u=2*(1-e)*(1-p)/e
 a=q*q*(2-x*x-y*y)
 r=2*q*q*np.sqrt(max(0,(1-x*x)*(1-y*y)))
 m=a+(t*(x+y)+u)**2;n=a+t*t*(x-y)**2
 b=np.clip((n-m)/2,-r,r)
 return h*2*(1-e)**2+h*e*e*u*x+e*e*(np.sqrt(max(m+b,0))+np.sqrt(max(n-b,0)))
for p,v in [(.85,.95),(.8,1),(.91,.92),(.75,1)]:
 def best(e):return differential_evolution(lambda w:-val(w,e,p,v),[(-1,1)]*2,tol=1e-11,seed=42)
 e0=2/(1+np.sqrt(2)*p*v)
 e1=brentq(lambda e:best(e).fun+2,.8,.99999)
 print(p,v,e0,e1,best(e1).x,-best(e0).fun)

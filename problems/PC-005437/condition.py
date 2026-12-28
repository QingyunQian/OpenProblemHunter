
import numpy as np
from scipy.optimize import root
def theory(T,p=3):
 def eq(x):
    q,m=x
    r=1-q
    s=r+m*q
    return [p*q**(p-2)*r*s/(2*T*T)-1,m*m*q**p/(2*T*T)+np.log(r/s)+m*q/s]
 q,m=root(eq,[.8,.7]).x
 A=1/(1-q);B=-q*A/(1-q+m*q)
 a=A*A+2*A*B+2*B*B-p*(p-1)*q**(p-2)/(2*T*T)
 b=A*B+2*B*B
 c=2*B*B
 M=np.array([[a,2*(m-2)*b,(m-2)*(m-3)*c/2],
 [b,a+(m-2)*b+(m-3)*c,(m-3)*b+(m-3)*(m-4)*c/2],
 [c,4*b+2*(m-4)*c,a+2*(m-4)*b+(m-4)*(m-5)*c/2]])
 V=np.linalg.solve(M,[1,0,0])
 print(T,q,m,eq([q,m]),a-2*b+c,V,V[0]-V[-1])

 if max(abs(np.array(eq([q,m]))))>1e-9:raise ValueError('saddle')
 print('fixed-m diagnostic only',V[0]-V[2],m*V[2]/2,(1-m/2)*V[2])

 s=1-q+m*q
 fmm=.5*q**p/T**2-.5*q**2/s**2
 fqm=m*(m-1)*.5*q*q/((1-q)*s**2)
 fqq=m*(m-1)*.5*((p-2)/((1-q)*s)-q/((1-q)**2*s)+q*(m-1)/((1-q)*s**2))
 dqm=-fqm/fqq
 print('fmm fqm fqq',fmm,fqm,fqq,dqm,fmm-fqm**2/fqq,'sub',dqm**2/(fmm-fqm**2/fqq))
 corr=dqm**2/(fmm-fqm**2/fqq)
 assert abs(V[2]-corr)<1.e-9
 print("conditioned thermal, state, disorder",V[0]-V[2],0.,0.)
theory(.4)

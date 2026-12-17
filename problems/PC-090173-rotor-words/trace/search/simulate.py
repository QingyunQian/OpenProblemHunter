import numpy as np
import scipy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import root
pi=np.pi
def rhs(t,s):
 x,y,p,q=s
 return (p,q,-np.sin(x)*(2*np.cos(x)+np.cos(y)),-3*np.cos(x)*np.sin(y))
def end(t,s):return s[1]-s[0]
def end2(t,s):return 2*pi-s[1]-s[0]
end.terminal=end2.terminal=True
def arc(z,branch=0,tol=2e-10):
 y,q=z
 s=3.5+2*np.cos(y)-q*q/3
 if s<=0 or y<=0 or y>=2*pi:raise ValueError
 res=solve_ivp(rhs,[0,5],[0,y,np.sqrt(s),q],events=[end,end2],rtol=tol,atol=tol,method='DOP853')
 if len(res.t_events[0])==0:raise ValueError
 x,y,p,q=res.y[:,-1]
 a=np.array([2*x,1.5*p+0.5*q])
 return (a if branch else np.array([2*pi,0])-a),res.t[-1]
def F(z,b=0):return arc(z,b)[0]
def deriv(z,b=0):
 d=np.eye(2)*1.e-5
 return np.column_stack([(F(z+t,b)-F(z-t,b))/2.e-5 for t in d])
if __name__=='__main__':
 for q in np.arange(-2.,1.05,.2):
  try:print('q',round(q,2),arc([pi,q],0))
  except ValueError:pass
 for init in [[pi,-1],[pi,-1.6],[pi,-.5],[2.,-1.0],[1.6,-2.0]]:
  try:
   z=root(lambda v:F(v)-v,init).x
   D=deriv(z)
   print('fixed',z,arc(z),D,np.linalg.eig(D))
  except ValueError:pass

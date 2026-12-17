from simulate import *
from scipy.optimize import brentq
def mid(z):
 y,q=z;s=3.5+2*np.cos(y)-q*q/3
 if s<=0 or y<=0 or y>=2*pi: raise ValueError
 def bis(t,s): return s[1]-3*s[0]
 bis.terminal=True
 res=solve_ivp(rhs,[0,5],[0,y,np.sqrt(s),q],events=[end,end2,bis],rtol=3e-10,atol=3e-10,method='DOP853')
 if len(res.t_events[2])==0:raise ValueError
 x,y,p,q=res.y[:,-1]
 return p+q
def go(z,w):
 for b in w:z=F(z,int(b))
 return z
if __name__=='__main__':
 for w in ['10','100','1000','1','11']:
  def fun(y):return mid(go((y,0),w))
  last=None;l=[]
  for y in np.linspace(.02,pi-.00001,800):
   try:
    v=fun(y);l.append((abs(v),y,v))
    if last and last[1]*v<0:
     k=brentq(fun,last[0],y)
     print(w,'found',k,go((k,0),w))
    last=(y,v)
   except ValueError:last=None
  print(w,sorted(l)[:3],len(l),flush=True)

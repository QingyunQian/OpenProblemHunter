import numpy as np
from scipy.optimize import minimize
e0=np.array([1100,-4363,10619,-21886,40902,-71337,117805,-183667,277282,-385888,481043,-623102])/100
w0=np.array([1514,2842,5331,9296,15268,23793,35268,47056,58382,63097,37922,7045])/100
def mesh():
 r=list(range(1,257,2)); g=[1]*128
 for i in range(7,37):
  N=2**i;k=np.arange(1.,16)
  u=np.diag(0.5*k*np.sqrt((N*N-k*k)/(4*k*k-1)),1)
  x,v=np.linalg.eigh(u.T+u)
  r.extend(3*N+2*x); g.extend(v[0]**2*N)
 return np.array(r)[:,None],np.array(g)
r,g=mesh()
def fun(y,sgn,out=False):
 e,w=np.exp(y).reshape(2,-1); e*=sgn
 inv=1/(r*r+e*e); A=r*w*inv; B=e*w*inv
 a=A.sum(1); b=B.sum(1)
 D=1+a*a+b*b; t=4*b*b/D**2
 m1=g@t; z=g@t**2/m1
 if out:print('mom',m1,z*1.5-1,'T',t[:12],'shape',t[:96:8]);return
 f=g*(1.5/m1)*(z-2*t)
 da=-4*a*t/D*f; db=(8*b/D**2-4*b*t/D)*f
 P=A*da[:,None]+B*db[:,None]
 return 1-z*1.5,np.r_[(B*db[:,None]-2*inv*(e*e)*P).sum(0),P.sum(0)]
def solve(e,w,id='a',maxiter=3000):
 s=np.sign(e); x=np.log(np.abs(np.r_[e,w]))
 v=minimize(fun,x,jac=True,args=(s,),method='L-BFGS-B',options={'ftol':2e-16,'gtol':1e-12,'maxiter':maxiter,'maxcor':40,'maxls':60})
 print(id,v.nit,-v.fun,abs(v.jac).max(),v.message)
 e,w=np.exp(v.x).reshape(2,-1); e*=s
 print(e,w)
 np.savetxt(id+'.txt',np.c_[e,w])
 return e,w
if __name__=='__main__':
 for sc in [.005,.02,.05,.1,1,5,50]:
  fun(np.log(np.abs(np.r_[e0,w0]*sc)),np.sign(e0),True)
 e,w=solve(e0,w0)
 for j in range(6):
  e,w=solve(np.r_[e,-1.5*e[-1]],np.r_[w,w[-1]/8],f'b{j}')

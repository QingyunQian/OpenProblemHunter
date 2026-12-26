import numpy as np
from scipy.linalg import eigh
def rt(h):
 e,U=eigh(h)
 return (U*np.sqrt(np.maximum(e,0)))@U.T
def one(n,L,j):
 r=(np.arange(n)+.5)*L/n; p=np.hypot(r,1); c=1/p;s=r/p
 z=np.arange(1,n+1)
 def lap(q):
  w=z[:-1]*q[1:-1]
  return (np.diag((np.r_[0,w]+z*q[1:])/(z-.5))+np.diag(-w/np.sqrt((z[:-1]-.5)*(z[:-1]+.5)),1)+np.diag(-w/np.sqrt((z[:-1]-.5)*(z[:-1]+.5)),-1))*(n/L)**2
 a=lap(np.ones(n+1))
 b=lap(np.hypot(np.arange(n+1)*L/n,1))
 Q=rt(a+np.diag(((j-c)/r)**2))
 q=rt((b+np.diag(((j-c)/r)**2*p))*np.sqrt(p[:,None]*p[None,:]))/np.sqrt(p[:,None]*p[None,:])
 Y=np.zeros_like(a)
 for f,l in zip([.5*(1+c),s/np.sqrt(2),.5*(1-c)],[j-1,j,j+1]):
  Y+=f[:,None]*rt(a+np.diag((l/r)**2))*f
 def show(X):
  U=np.sqrt(p[:,None]*p[None,:])*X
  e=eigh(U[:n//4,:n//4],eigvals_only=True)
  return np.array([e.min(),e.max(),np.sum(e< -1e-4),np.sum(e>1e-4)]).round(7)
 print(j,'q-R',show(q-Q),'Y-q',show(Y-q),'Y-R',show(Y-Q),flush=True)
for j in [0,1,-1,2,-2]:one(1040,32,j)

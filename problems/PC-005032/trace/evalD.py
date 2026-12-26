import numpy as np
from scipy.linalg import eigh
for j in [0,-1,-2,-4,-16]:
 n=860;L=14.; h=L/n; u=(np.arange(n)+.5)*h; p=np.cosh(u); z=np.sinh(u); w=np.sinh(np.arange(1,n)*h);c=1/p
 def lap(g):
  a=np.r_[0,w*g,0]/h**2
  t=-a[1:-1]/np.sqrt(z[:-1]*z[1:]);return np.diag((a[1:]+a[:-1])/z)+np.diag(t,1)+np.diag(t,-1)
 A=lap(np.ones(n-1))+np.diag(((j*p-1)/z)**2)
 e,U=eigh(A); K=(U*np.sqrt(e))@U.T
 B=lap(w**2/np.hypot(1,w)**3)+np.diag((j*p-1)*c**3)+(K*c**3)@K
 for mat in [B,K*c@K-lap(1/np.hypot(1,w))-np.diag(c*((j*p-1)/z)**2)]:
  v,f=eigh(np.sqrt(p[:,None]*p[None,:])*mat,subset_by_index=(0,1));print(j,v,np.round(f[:,0][::50],3))

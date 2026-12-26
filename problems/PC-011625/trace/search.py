import numpy as np
import itertools as it
import scipy.optimize as spo
a=np.array(list(it.product([-1,1],repeat=3)))
t=a.prod(axis=1); b=a[t==1]
A,C,B=map(np.array,zip(*it.product(a,a,b)))
y=((C-A)*B).sum(axis=1)-3*sum(A[:,i]*B[:,j]*C[:,k] for i,j,k in it.permutations(range(3)))
one=np.ones(len(y))
Z=np.array([B[:,i]*v*w for i in range(3) for j,v in enumerate([one,*A.T]) for k,w in enumerate([one,*C.T]) if not ((j==0 and k==i+1) or (j==i+1 and k==0) or (j*k>0 and len({i+1,j,k})==3))])
E=np.vstack([np.repeat(np.eye(64),4,1),Z])
def cost(r,s,al=0,be=0):
 u=(1+t*(al+a@r))/8; v=(1+t*(be+a@s))/8
 return spo.linprog(-y,A_eq=E,b_eq=np.r_[np.outer(u,v).ravel(),np.zeros(len(Z))],method="highs")
if __name__=="__main__":
 for r in ([0,0,0],[.1,0,0],[.1,.1,.1],[.5,0,0],[.3,.3,-.2],[.8,.8,.8]):
  for p,q in [(0,0),(-.3,.3),(.3,-.3)]:
   w=cost(r,r,p,q)
   if w.success:print(r,p,q,-w.fun)

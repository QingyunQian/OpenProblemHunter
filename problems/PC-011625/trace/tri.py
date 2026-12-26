from search import *
from collections import Counter
import scipy.sparse as sp
axes=(1+t*(b@a.T))/8
def vertices(sign,perm):
 r=[(1+sign*t)/8]
 for k in [1,2,3,4]:r.append(axes[list(perm[:k])].mean(axis=0))
 return np.array(r)
def solve(P,Q):
 M=np.array([np.outer(u,v).ravel() for u,v in it.product(P,Q)])
 Z0=np.vstack([E,np.zeros(len(y))]);N=np.zeros((len(E)+1,len(M))); N[:64,:]=-M.T;N[-1,:]=1
 return spo.linprog(-np.r_[y,np.zeros(len(M))],A_eq=sp.csr_matrix(np.c_[Z0,N]),b_eq=np.r_[np.zeros(len(E)),1],method='highs')
if __name__=='__main__':
 for al,be in it.product([-1,1],repeat=2):
  p=vertices(al,range(4))
  results=[]
  for perm in it.permutations(range(4)):
   w=solve(p,vertices(be,perm))
   if not w.success:print('fail');break
   results.append(round(-w.fun,6))
  print(al,be,Counter(results))

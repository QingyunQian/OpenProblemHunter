from deep2 import *
from scipy.sparse import csc_matrix
from fractions import Fraction as F
def arcs(V,s,nb):
 for i,(t,j) in enumerate(V):
  a=(s,tuple(sorted(l-k for r,(k,l) in enumerate(V) if i!=r)))
  b=(j,nb[i])
  yield (t,min(a,b),max(a,b)),int(a<b)-int(a>b)
def weights(V,s,nb):
 a=[j-t for t,j in V]
 count=sum(1 for i in range(3) if s+a[i]==4)
 value=sum(1 for i in range(3) if s+a[i]==4 for k in range(3) if k!=i for x in nb[k] if a[k]+x>=3)
 return 2*value-count
def solve(plus):
 pat=list(patterns2())
 C=[list(arcs(*p)) for p in pat];ks=sorted(set(k for c in C for k,v in c if v))
 print(len(C),len(ks))
 z=np.zeros((len(ks),len(C)))
 for i,c in enumerate(C):
  for k,v in c:
   if v:z[ks.index(k),i]+=v
 A=np.array([weights(*p) for p in pat])
 # upper bound on local s via flow + cost q*weights
 M=np.vstack([z,A if plus else A*0,np.ones(len(C))]).T
 res=op.linprog(np.r_[np.zeros(len(ks)+1),1.],A_ub=-csc_matrix(M),b_ub=[-s for V,s,nb in pat],bounds=[(None,None)]*len(ks)+[(0,None),(0,None)],method='highs')
 print(res.fun)
 L=[F(x).limit_denominator(10000) for x in res.x]
 print('scale',L[-2:],len(set(L)),max(x.denominator for x in L))
 print('nonzeros',sum(bool(y) for y in L))
 for i,u in enumerate(res.ineqlin.marginals):
  if -u>1e-7:print(-u,pat[i],A[i])
 import math
 den=math.lcm(*(x.denominator for x in L))
 prices={k:int(y*den) for k,y in zip(ks,L) if y}
 print(den)
 for t in (0,1,2):
  print(t,{(a,b):l for (e,a,b),l in prices.items() if e==t})
 Path('prices'+str(int(plus))+'.txt').write_text('C='+repr(prices)+'\nscale='+repr(den)+'\nw='+str(int(L[-2]*den))+'\nbound='+str(int(L[-1]*den))+'\n')
from pathlib import Path
solve(True)
solve(False)

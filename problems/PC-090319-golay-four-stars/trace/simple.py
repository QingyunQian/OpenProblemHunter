from deep2 import *
from pathlib import Path
from fractions import Fraction as F
def arcs(V,s,nb,m):
 for i,(t,j) in enumerate(V):
  def cls(v,a):
   return (v,sum(max(0,u-1) for u in a)) if m==0 else (v,max(a)) if m==1 else (v,tuple(sorted(a)))
  a=cls(s,[l-k for r,(k,l) in enumerate(V) if i!=r]);b=cls(j,nb[i])
  yield (t,min(a,b),max(a,b)),int(a<b)-int(a>b)
def solve(m,pat):
 import math
 from scipy.sparse import csc_matrix
 C=[list(arcs(*p,m)) for p in pat];ks=sorted(set(k for c in C for k,v in c if v))
 z=np.zeros((len(ks),len(C)))
 for i,c in enumerate(C):
  for k,v in c:
   if v:z[ks.index(k),i]+=v
 M=np.vstack([z,-z]).T
 r=op.linprog(np.ones(2*len(ks)),A_ub=-csc_matrix(M),b_ub=[21-11*s for V,s,nb in pat],method='highs')
 print(m,len(ks),r.fun)
 if not r.success:return
 L=[F(x).limit_denominator(100000) for x in r.x[:len(ks)]-r.x[len(ks):]]
 den=math.lcm(*(x.denominator for x in L))
 prices={k:int(y*den) for k,y in zip(ks,L) if y}
 print(den,len(prices))
 assert all(sum(prices.get(k,0)*v for k,v in c)>=den*(11*s-21) for c,(V,s,nb) in zip(C,pat))
 Path('small'+str(m)+'.txt').write_text('C='+repr(prices)+'\nscale='+repr(den)+'\n')
pat=list(patterns2())
for m in range(3):solve(m,pat)

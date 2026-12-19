from deep import *
from functools import lru_cache
@lru_cache(None)
def neighbors(t,s,j):
 return sorted(set(tuple(sorted(l-k for k,l in list(W)[:i]+list(W)[i+1:])) for W,a,b in vertices(100) for i,e in enumerate(W) if j==a and e==(t,s)))
def patterns2():
 for V,s,g in vertices(100):
  for nb in product(*(neighbors(t,s,j) for t,j in V)):
   a=[j-t for t,j in V]
   if any(s+a[i]+max(nb[i])>5 for i in range(3)):continue
   ok=True
   for i,(t,j) in enumerate(V):
    v=s+j-t; w=[l-k for r,(k,l) in enumerate(V) if i!=r]+list(nb[i])
    if any(v+x+y>7 for x,y in combinations(w,2)):ok=False
    if sum(1 for x,y in combinations(w,2) if v+x+y>=7)>1:ok=False
    if v==4 and sum(1 for k in range(3) if k!=i for x in nb[k] if a[k]+x>=3)>1:ok=False
   if ok: yield V,s,nb
if __name__=='__main__':lp(patterns2())

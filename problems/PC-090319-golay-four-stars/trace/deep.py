from charge import *
import scipy.optimize as op,numpy as np
def patterns():
 for V,s,g in vertices(100):
  opts=[]
  for t,j in V:
   opts.append(sorted(set(tuple(sorted(l-k for k,l in list(W)[:i]+list(W)[i+1:])) for W,a,b in vertices(100) for i,e in enumerate(W) if j==a and e==(t,s))))
  for nb in product(*opts):
   ok=True
   for i,(t,j) in enumerate(V):
    v=s+j-t; w=[l-k for r,(k,l) in enumerate(V) if i!=r]+list(nb[i])
    if v+sum(sorted(w)[2:])>=7 and sum(1 for a,b in combinations(w,2) if v+a+b>=7)>1:ok=False
   if ok: yield V,s,nb

def lp(pat):
 pat=list(pat)
 def edges(V,s,nb):
  c=Counter()
  for i,(t,j) in enumerate(V):
   a=(s,tuple(sorted(l-k for r,(k,l) in enumerate(V) if i!=r)))
   b=(j,nb[i])
   c[(t,a,b)]+=1;c[(t,b,a)]-=1
  return c
 C=[edges(*p) for p in pat];ks=set().union(*C)
 M=np.array([[c[k] for c in C] for k in ks]+[[1]*len(C)])
 ans=op.linprog([-s for _,s,_ in pat],A_eq=M,b_eq=[0]*len(ks)+[1])
 print(len(pat),ans.fun)
 for x,p in zip(ans.x,pat):
  if x>1e-7:print(round(x,4),p)
if __name__=='__main__': lp(patterns())

from instance import *
from collections import Counter
v=[10, 13, 18, 30, 38, 54, 93, 113, 115, 134, 138, 294, 335, 350, 355, 378, 434, 475, 490, 495, 518, 730, 771, 790, 791, 794, 798, 810, 814, 815, 831]
assert len(v)==len(set(v))==31 and min(v)>=0 and max(v)<1120
def lowrank(a):
 p={}
 for w in a:
  while w:
   k=w&-w
   if k not in p:p[k]=w;break
   w^=p[k]
 return len(p)
h=list(forward(HA,GB));z=list(forward(GA,HB,True))
w=sum(1<<i for i in v)
assert all((w&r).bit_count()%2==0 for r in h)
assert lowrank(z)==636 and lowrank([w]+z)==637
print('Z weight',w.bit_count(),'syndrome 0, rank 636 -> 637')
print('Zero-based support',*v)
x=edges()[0]
for s in (0,1):
 print('side',s,sorted(Counter(x[i][s] for i in v).items()))

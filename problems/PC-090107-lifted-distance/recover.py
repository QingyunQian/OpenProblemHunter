from instance import *
from collections import defaultdict
from itertools import combinations
x,z=edges()
hx,hz=rows(x,12),rows(z,16)
tag=tests(1120,hx,hz)
free=[10,14,15,18]
masks=[1718003826691,1649269555268,1099536990240,549789630531]
print([m.bit_count()for m in masks])
v=sum(1<<(20*j+u)for u,m in zip(free,masks)for j in range(56)if m>>j&1)
def syndrome(w):
 return sum(1<<j for j,h in enumerate(hx)if (w&h).bit_count()%2)
def tags(w):
 return sum(1<<j for j,h in enumerate(tag)if (w&h).bit_count()%2)
d=defaultdict(list)
s=syndrome(v)
print('s',s,'v',v.bit_count(),'t',tags(v))
for u in range(20):
 if u in free: continue
 for j,k,l in combinations(range(56),3):
  if x[20*j+u][2]^x[20*k+u][2]^x[20*l+u][2]:continue
  y=(1<<(20*j+u))^(1<<(20*k+u))^(1<<(20*l+u))
  t=syndrome(y)
  for z in d[t^s]:
   w=v^y^z
   if tags(w):
    print('wt',w.bit_count(),syndrome(w),tags(w),len(basis(hz+[w])))
    print([i for i in range(1120)if w>>i&1])
  d[t].append(y)

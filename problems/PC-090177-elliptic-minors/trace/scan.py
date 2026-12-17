import sys,contextlib
sys.path.insert(0,'orig')
from sieve import *
def powlist(c,n=16):
 p=[16]
 for i in range(1,n+1):
  p.append(-sum(c[j]*p[i-j] for j in range(1,min(i,len(c))))-(i*c[i] if i<len(c) else 0))
 return p
for d in range(6528,6542):
 sols=sieve(d)
 for c in sols[:12]:
  k=max(i for i in range(17) if c[i])
  p=powlist(c)
  print(c[:k+1],[(v&-v).bit_length()-1-i for i,v in enumerate(p)][1:10])

import itertools,collections,math,functools
def rec(w,m,i=0):
 if i==8:
  if not w: yield tuple(m)
  return
 for c in range(0,w+1,2 if i<3 else 1): yield from rec(w-c,m+[c],i+1)
def schedules(W=19):
 sc=collections.defaultdict(set)
 for pat in rec(W,[]):
  s=sorted(range(8),key=lambda i:(-pat[i],i)); f=tuple(sorted(s[:2])); e=tuple(pat[i] if i not in f else 0 for i in range(8))
  sc[f].add(e)
 return sc
P=[math.comb(41,w) for w in range(27)]
def cost(v):return math.prod(P[i] for i in v)

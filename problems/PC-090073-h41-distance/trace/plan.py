import itertools,collections,math,functools
def rec(w,m,i=0):
 if i==8:
  if not w: yield tuple(m)
  return
 for c in range(0,w+1,2 if i<3 else 1): yield from rec(w-c,m+[c],i+1)
def schedules(W=18):
 sc=collections.defaultdict(set)
 for pat in rec(W,[]):
  s=sorted(range(8),key=lambda i:(-pat[i],i)); f=tuple(sorted(s[:2])); e=tuple(pat[i] if i not in f else 0 for i in range(8))
  sc[f].add(e)
 return sc
P=[math.comb(41,w) for w in range(27)]
def cost(v):return math.prod(P[i] for i in v)
@functools.lru_cache(None)
def best(v):
 opts=[]
 for mask in range(256):
  if any(mask>>i&1 and not w for i,w in enumerate(v)):continue
  a=tuple(w if mask>>i&1 else 0 for i,w in enumerate(v));b=tuple(x-y for x,y in zip(v,a));ca=cost(a);cb=cost(b)
  opts.append((ca+cb,max(ca,cb),a,b))
 return min(opts)
def inspect():
 sc=schedules();print(len(sc),sum(map(len,sc.values())))
 counts=collections.Counter();seen=collections.Counter();ac=collections.Counter()
 for f,sets in sc.items():
  for t in sets:
   cc,cm,a,b=best(t);counts[sum(t)]+=cc/41;seen[sum(t)]+=cost(t)/41/2**41
   for x in a,b:ac[f,x]=cost(x)/41
 print('costs',sum(counts.values()),counts)
 print('dedup',sum(ac.values()),ac.most_common(4))
 print('candidates',sum(seen.values()),seen)
if __name__=='__main__':inspect()

from plan import *
from itertools import combinations
from collections import defaultdict,Counter
from functools import lru_cache
@lru_cache(None)
def weights(v):return max(1,cost(v)//41)
def fmt(v):return ''.join(map(str,v))
@lru_cache(None)
def sides(v):
 idx=[i for i in range(8) if v[i]]
 out=[]
 for mask in range(1<<max(0,len(idx)-1)):
  a=tuple(v[j] if j in idx and mask>>idx.index(j)&1 else 0 for j in range(8))
  b=tuple(x-y for x,y in zip(v,a)); ca,cb=weights(a),weights(b)
  if ca<cb:a,b,ca,cb=b,a,cb,ca
  if sum(a)>8 or sum(b)>7 or ca>400000000: continue
  if cb>14800000 and cb!=174824000:continue
  out.append((a,b,ca,cb))
  if ca==cb:out.append((b,a,cb,ca))
 return out
def split(m):
 m2=sorted(m)[-2]
 for i,j in combinations(range(8),2):
  if min(m[i],m[j])!=m2 or max(m[i],m[j])!=max(m): continue
  v=tuple(0 if k in(i,j)else t for k,t in enumerate(m))
  for a,b,ca,cb in sides(v):yield (i,j,a),b,ca,cb
def generate():
 # At exact weight 20, f,g must be positive if the pattern was not covered
 # at a smaller cutoff. With one nonzero block we still test the zero exterior.
 patterns=list(rec(20,[]))
 groups=defaultdict(list)
 for m in patterns:
  s=tuple(sorted(m,reverse=True)[2:]);groups[s].append(m)
 def price(s):
  return min(ca+cb for a,b,ca,cb in sides(s+(0,0)))
 jobs={}; cover=set()
 for s in sorted(groups,key=lambda s:(-price(s),s)):
  remaining=set(groups[s]); bids=defaultdict(list)
  for m in groups[s]:
   for key,b,ca,cb in split(m):
    bids[key].append((m,b,ca,cb))
  def score(key,v):
   cost=0 if key in jobs else v[0][2]
   return ((cost+1.5*sum(y[-1] for y in v))/len(v),cost,key)
  # Full greedy for costly high-degree profiles, single pass for cheap ones
  if len(groups[s])<1500 and price(s)>=6000000:
   while remaining:
    key=min(bids,key=lambda k:score(k,bids[k]))
    for m,b,ca,cb in bids[key]:jobs.setdefault(key,set()).add(b);remaining.remove(m)
    bids={k:[z for z in v if z[0]in remaining]for k,v in bids.items()};bids={k:v for k,v in bids.items() if v}
  else:
   for key in sorted(bids,key=lambda k:score(k,bids[k])):
    for m,b,ca,cb in bids[key]:
     if m in remaining:jobs.setdefault(key,set()).add(b);remaining.remove(m)
  assert not remaining
 print('weight 20 compositions',len(patterns))
 rows=[]
 for (i,j,a),bs in sorted(jobs.items()):
  tab=[];n=0
  def add():
   rows.append((i,j,weights(a),n,fmt(a),len(tab),*(fmt(b) for b in tab)))
  for b in sorted(bs,key=lambda v:(-weights(v),v)):
   if n and n+weights(b)>15000000:add();tab=[];n=0
   n+=weights(b);tab.append(b)
  if tab:add()
 print('batches, queries, insertions',len(rows),sum(r[2]for r in rows),sum(r[3]for r in rows))
 with open('plan20.txt','w')as out:
  for row in rows:print(*row,file=out)
if __name__=='__main__':generate()

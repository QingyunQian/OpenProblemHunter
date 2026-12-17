"""Choose the side to enumerate once by sharing it among compatible splits."""
import sys, heapq
from collections import defaultdict
from functools import lru_cache
from math import prod,comb
from plan import schedules

@lru_cache(None)
def cost(v):
 return max(1,prod(comb(41,int(j)) for j in v)//41)

@lru_cache(None)
def options(v):
 idx=[i for i,x in enumerate(v) if x!='0']
 out=[]
 for m in range(1<<len(idx)):
  a=list('00000000');b=list(v)
  for j,i in enumerate(idx):
   if m>>j&1:a[i]=b[i];b[i]='0'
  a=''.join(a);b=''.join(b)
  if max(sum(map(int,a)),sum(map(int,b)))>9:continue
  if cost(b)<=cap and cost(a)<=30000000000:
   out.append((a,b))
 return out

def solve(rows):
 opts={v:options(v) for v in sorted(rows)}
 value={v:min(cost(a)+cost(b) for a,b in o) for v,o in opts.items()}
 by=defaultdict(list)
 for v,o in opts.items():
  for a,b in o:
   if cost(b)<=value[v] and cost(a)<=80*value[v]:
    by[a].append((v,b))
 def get(a):
  groups=[]
  tot=0
  for v,b in by[a]:
   d=value[v]-cost(b)
   if d>0:
    groups.append((d,v,b))
    tot+=cost(b)
  if not groups:return 0,[]
  if tot>cap:
   groups.sort(key=lambda x:(x[0]/cost(x[2]),x[0]),reverse=True)
   left=cap;good=[]
   for d,v,b in groups:
    if cost(b)<=left:good.append((d,v,b));left-=cost(b)
   groups=good
  return sum(d for d,v,b in groups)/cost(a),groups
 heap=[(-get(a)[0],a) for a in by];heapq.heapify(heap)
 used=defaultdict(list)
 while heap:
  minus,a=heapq.heappop(heap)
  gain,group=get(a)
  if gain<1:continue
  if heap and gain<-heap[0][0]*0.99:
   heapq.heappush(heap,(-gain,a));continue
  for d,v,b in group:
   assert value[v]>0
   value[v]=0;used[a].append(b)
  if any(value[v]>0 for v,b in by[a]):heapq.heappush(heap,(-get(a)[0],a))
 for v in value:
  if not value[v]:continue
  _,a,b=min((cost(a)+cost(b),a,b)for a,b in opts[v]);used[a].append(b)
 # Coordinate descent, keeping every covered row assigned exactly once.
 chosen={v:a for a,bs in used.items() for b in bs for v in [''.join(max(i,j)for i,j in zip(a,b))]}
 assert set(chosen)==set(rows)
 for step in range(3):
  others={}
  for a,bs in sorted(list(used.items()),key=lambda p:-cost(p[0])):
   if not bs:continue
   best=[];total=0
   for b in bs:
    v=''.join(max(i,j)for i,j in zip(a,b))
    vcost,x,y=min((cost(y),x,y)for x,y in opts[v] if used.get(x))
    if vcost<cost(b):best.append((x,y))
    else:best.append((a,b))
    total+=vcost
   if total<sum(map(cost,bs)):
    used[a]=[]
    for x,y in best:used[x].append(y)
 for a,bs in sorted(used.items(),key=lambda p:(-cost(p[0]),p[0])):
  packs=[]
  for b in sorted(bs,key=lambda x:(-cost(x),x)):
   for p in packs:
    if p[0]+cost(b)<=cap:break
   else:
    p=[0,[]];packs.append(p)
   p[0]+=cost(b);p[1].append(b)
  for n,group in packs:yield cost(a),n,a,group

def build(w):
 sc=schedules(w)
 for k,v in schedules(w-1).items():sc[k].update(v)
 q=c=0
 with open(f'new{w}.txt','w')as out:
  for (i,j),rows in sorted(sc.items()):
   for x,y,a,bs in solve({''.join(map(str,v)) for v in rows}):
    print(i,j,x,y,a,len(bs),*bs,file=out)
    q+=x;c+=y
   print(w,i,j,q,c,flush=True)
 print('total',w,q,c,q+c,flush=True)
cap=int(sys.argv[1])
for w in sys.argv[2:]:build(int(w))

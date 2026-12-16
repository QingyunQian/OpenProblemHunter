from plan import *
import sys
from collections import defaultdict
from functools import lru_cache
@lru_cache(None)
def weights(v):return max(1,cost(v)//41)
def schedule(sets,maxN):
 pairs=defaultdict(set)
 for v in sorted(sets,key=lambda x:(-sum(x),-cost(x),x)):
  assert max(v)<=7
  opts=[]; idx=[i for i in range(8)if v[i]]
  for mask in range(1<<max(0,len(idx)-1)):
   a=[0]*8;b=list(v)
   for j,i in enumerate(idx):
    if mask>>j&1:a[i],b[i]=b[i],0
   a,b=tuple(a),tuple(b);ca=weights(a);cb=weights(b)
   if ca<cb:a,b,ca,cb=b,a,cb,ca
   if cb>maxN or max(sum(a),sum(b))>9:continue
   opts.append(((ca if a not in pairs else 0)+2*cb,ca+cb,a,b))
  _,_,a,b=min(opts);pairs[a].add(b)
 cover=set()
 for a,bs in pairs.items():
  tab=[];nn=0
  for b in sorted(bs,key=lambda z:(-weights(z),z)):
   assert all(not x*y for x,y in zip(a,b))
   cover.add(tuple(x+y for x,y in zip(a,b)))
   if nn+weights(b)>maxN:
    yield a,tab
    tab=[];nn=0
   nn+=weights(b);tab.append(b)
  if tab:yield a,tab
 assert cover==sets
def fmt(v):return ''.join(map(str,v))
def build(W,maxN=200000000):
 sc=schedules(W)
 for k,v in schedules(W-1).items():sc[k].update(v)
 cs=ct=0;pp=[]
 with open('plan%d.txt'%W,'w')as out:
  for (i,j),sets in sorted(sc.items()):
   cq=ci=0
   for a,bs in schedule(sets,maxN):
    sa=weights(a);sb=sum(map(weights,bs))
    cs+=sa;ct+=sb;cq+=sa;ci+=sb
    print(i,j,sa,sb,fmt(a),len(bs),*(fmt(v)for v in bs),file=out)
   pp.append((i,j,cq,ci))
 print('W',W,'queries',cs,'inserts',ct)
 print(*pp)
for w in sys.argv[1:]:build(int(w))

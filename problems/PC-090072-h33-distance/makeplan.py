"""Schedule H33 classical exclusions. Python 3.10+."""
from plan import cost,schedules
from collections import defaultdict
from itertools import product
from math import comb
from functools import lru_cache
import json
@lru_cache(None)
def weights(v):
 n=cost(v);w=min((x for x in v if x),default=0)
 if not w:return 1
 assert w<=5
 return (n//comb(33,w))*((comb(33,w)+32)//33)
def schedule(sets):
 pairs=defaultdict(set)
 for v in sorted(sets,key=lambda x:(-sum(x),-cost(x),x)):
  assert max(v)<=5
  opts=[]; idx=[i for i in range(9)if v[i]]
  for mask in range(1<<max(0,len(idx)-1)):
   a=[0]*9;b=list(v)
   for j,i in enumerate(idx):
    if mask>>j&1:a[i],b[i]=b[i],0
   a,b=tuple(a),tuple(b);ca=weights(a);cb=weights(b)
   if ca<cb:a,b,ca,cb=b,a,cb,ca
   if cb>8_000_000 or max(sum(a),sum(b))>7:continue
   opts.append(((ca if a not in pairs else 0)+2*cb,ca+cb,a,b))
  _,_,a,b=min(opts);pairs[a].add(b)
 cover=set()
 for a,bs in pairs.items():
  tab=[];nn=0
  for b in sorted(bs,key=lambda z:(-weights(z),z)):
   assert all(not x*y for x,y in zip(a,b))
   cover.add(tuple(x+y for x,y in zip(a,b)))
   if nn+weights(b)>15_000_000:
    yield a,tab
    tab=[];nn=0
   nn+=weights(b);tab.append(b)
  if tab:yield a,tab
 assert cover==sets
def fmt(v):return ''.join(map(str,v))
def build():
 sc=schedules()
 for k,v in schedules(16).items():sc[k].update(v)
 cs=ct=0
 with open('plan.txt','w')as out:
  for (i,j),sets in sorted(sc.items()):
   for a,bs in schedule(sets):
    sa=weights(a);sb=sum(map(weights,bs))
    cs+=sa;ct+=sb
    print(i,j,sa,sb,fmt(a),len(bs),*(fmt(v)for v in bs),file=out)
 print('queries',cs,'inserts',ct)
 from instance import rebuild; a=rebuild();hx,hz=a['hx'],a['hz'];p=a['sector_exchange']
 assert sorted(p)==list(range(2970))
 assert {tuple(sorted(p[x] for x in row))for row in hx}=={tuple(sorted(row))for row in hz}
 H=[sum(1<<i for i,s in enumerate(hz)if j in s)for j in range(2970)]
 def rot(x,t):return ((x<<t)|(x>>(33-t)))&((1<<33)-1)
 def block(x,k):return x>>(33*k)&((1<<33)-1)
 def checkshift(x,t):return sum(rot(block(x,k),t)<<(33*k)for k in range(27))
 assert all(checkshift(H[j//33*33],j%33)==H[j]for j in range(2970))
 with open('columns.txt','w')as out:
  for j in range(9):
   assert all(H[j*297+i]==H[i]<<(99*j)for i in range(297))
   x=H[33*j];assert x>>99==0
   assert [block(x,k).bit_count()for k in range(3)]==[2-int(j==k)for k in range(3)]
   print(*(block(x,k)for k in range(3)),file=out)
 with open('heavy.txt','w')as out:
  for j in range(9):
   x=H[2673+j*33]
   print(*(block(x,k)for k in range(27)),file=out)
if __name__=='__main__':build()

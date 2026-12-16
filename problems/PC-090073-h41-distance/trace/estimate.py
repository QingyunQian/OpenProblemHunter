from plan import *
import sys
for w in map(int,sys.argv[1:]):
 sc=schedules(w)
 for k,v in schedules(w-1).items():sc[k].update(v)
 print(w,len(sc),sum(map(len,sc.values())))
 ac=collections.Counter();maxt=collections.Counter();counts=collections.Counter();seen=collections.Counter()
 for f,sets in sc.items():
  for t in sets:
   cc,cm,a,b=best(t);counts[sum(t)]+=cc/41;seen[sum(t)]+=cost(t)/41/2**41
   maxt[max(sum(a),sum(b))]+=1
   for x in a,b:ac[f,x]=cost(x)/41
 print('costs',sum(counts.values()),counts)
 print('dedup',sum(ac.values()),ac.most_common(2),maxt)
 print('candidates',sum(seen.values()),seen,flush=True)

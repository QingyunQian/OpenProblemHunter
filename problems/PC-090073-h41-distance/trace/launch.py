import sys,subprocess,time
from collections import defaultdict
import heapq
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
costs=defaultdict(int)
for line in Path('plan19.txt').read_text().splitlines():
 f,g,a,b,*rest=line.split();costs[f,g]+=int(a)+int(b)*2.5
t0=time.time()
def run(key):
 f,g=key
 with open('pair'+f+g,'w')as log: rc=subprocess.call(['./classical',f,g],stdout=log)
 print(f,g,time.time()-t0,rc,flush=True)
 assert rc==0
with ThreadPoolExecutor(2) as pool:list(pool.map(run,sorted(costs,key=lambda k:-costs[k])))

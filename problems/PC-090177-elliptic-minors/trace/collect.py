from pathlib import Path
import sys,time,multiprocessing,contextlib,datetime
from math import comb,factorial,prod
def bound(r):
 c=[max(j for j in range(17) if max(0,j*r-16*i)**2*33<=j*(16-j)*r*(16-r)) for i in range(r)]
 return min(2*((prod(16-j for j in c)+factorial(r)-1)//factorial(r)),(16**r+r**r-1)//r**r)
def run(d):
 import importlib,sys
 sys.path.insert(0,'orig')
 from sieve import sieve
 import io
 start=time.monotonic()
 with contextlib.redirect_stdout(io.StringIO()) as out:
  passes=sieve(d)
 rows=[v[:1+max(i for i,q in enumerate(v) if q)] for v in passes]
 Path(f'r{d}.txt').write_text('\n'.join(' '.join(map(str,v)) for v in rows))
 left=[v for v in rows if abs(v[-1])>=bound(len(v)-1)]
 print(datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'),d,int(time.monotonic()-start),out.getvalue().strip(),len(left),left[:3],flush=True)
if __name__=='__main__':
 print([bound(r) for r in range(1,17)])
 with multiprocessing.Pool(5) as p:p.map(run,[6535,6536,6537,6538,6539])

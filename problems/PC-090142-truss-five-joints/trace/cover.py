from quick import *
from multiprocessing import Pool
from pathlib import Path
import datetime, sys
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def cut(lo,hi,p):
 d=len(p)%4; mid=(lo[d]+hi[d])/2
 l=lo.copy();l[d]=mid
 u=hi.copy();u[d]=mid
 return [(lo,u,p+'0'),(l,hi,p+'1')]
def skip(lo,hi):return lo[0]>=hi[2] or lo[1]>=0
def generate(box):
 lo,hi,p=box
 q=[box];res=[]
 while q:
  L,H,t=q.pop()
  if skip(L,H):continue
  # work always 43.57910520; final proof scaled down
  sol=compact(L,H,43.57910520)
  if sol is not None:
   res.append((t,sol))
  elif len(t)<min(65,len(p)+5):
   q.extend(cut(L,H,t))
  else:res.append((t,None))
 return res
def box(path):
 item=np.array([0,-2,0,-2.]),np.array([5,2,5,2.]),''
 for bit in path:item=cut(*item)[int(bit)]
 return item
def main():
 d=sys.argv[1]
 base=Path(d);base.mkdir(exist_ok=True)
 work=[box('')]
 with Pool(int(sys.argv[2])) as pool:
  for step in range(14):
   todo=[]
   count=0
   f=base/('batch%02d'%step)
   if f.exists():
    for line in f.read_text().splitlines():
     if len(line.split())==1:todo.append(box(line.strip()))
     else:count+=1
   else:
    with open(str(f)+'.tmp','w') as out:
     for group in pool.imap(generate,work,1):
      for p,v in group:
       if v is None:
        print(p,file=out)
        todo.append(box(p))
       else:
        print(p,*[f'{x:.14g}' for x in v],file=out)
        count+=1
    Path(str(f)+'.tmp').rename(f)
   print(stamp(),step,'certified',count,'unresolved',len(todo),flush=True)
   if not todo:break
   work=[item for t in todo for item in cut(*t) if not skip(*item[:2])]
if __name__=='__main__':main()

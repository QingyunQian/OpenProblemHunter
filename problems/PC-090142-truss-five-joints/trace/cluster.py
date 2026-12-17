from flex import *
from multiprocessing import Pool
from pathlib import Path
import datetime, sys
from cover import stamp,cut,box,skip
center=np.array([2.079,-.896,3.576,.985])
def dual(L,H):
 # margin for rounding, same objective across all
 T=43.57914
 vec=compact(L,H,T)
 if vec is not None:return [vec]
 x,y,u,v=L; X,Y,U,V=H
 # orient(A,Q,P)=u(y+1)-x(v+1)<0, orient(B,P,Q)=x(v-1)-u(y-1)>0
 if x>0 and u>0 and min(u*(1-Y),U*(1-Y)) + min(x*(v-1),X*(v-1))>0 and min(x*(v+1),X*(v+1))>max(u*(Y+1),U*(Y+1)):
  sol=compact(L,H,T,2)
  if sol is not None:
   alt=compact(L,H,T,4)
   if alt is not None:return [sol,alt]
 return None
def generate(item):
 lo,hi,p=item
 q=[item];res=[]
 while q:
  L,H,t=q.pop()
  if skip(L,H):continue
  if abs((L+H)/2-center).max()+((H-L)/2).max()<.035:
   res.append((t,[]));continue
  sol=dual(L,H)
  if sol is not None:res.append((t,sol))
  elif len(t)<min(48,len(p)+5):q.extend(cut(L,H,t))
  else:res.append((t,None))
 return res
def main():
 d=sys.argv[1]
 base=Path(d);base.mkdir(exist_ok=True)
 work=[box('')]
 with Pool(int(sys.argv[2])) as pool:
  for step in range(9):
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
        print(p,len(v),*[f"{x:.14g}" for vec in v for x in vec],file=out)
        count+=1
    Path(str(f)+'.tmp').rename(f)
   print(stamp(),step,'certified',count,'unresolved',len(todo),flush=True)
   if not todo:break
   work=[item for t in todo for item in cut(*t) if not skip(*item[:2])]
if __name__=='__main__':main()

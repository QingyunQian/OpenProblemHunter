from refine import *
from replay import WINS
import pathlib
def main(n):
 data=np.loadtxt('p%d.txt'%n);base=np.loadtxt('n%d.txt'%n)
 idx,kind=WINS[n];C=data[idx].mean(axis=0)
 H.setdata(base)
 for m,x,steps in [(1610,730,300),(2380,960,380),(n,0,470)]:
  E,ii,Y=H.prepare(m,C,x)({},steps)
  if E>0:print(t(),'skip',n,m,E,flush=True);continue
  R=H.pts.copy();R[ii]=Y
  print(t(),n,m,E,exact_diff(data,R),flush=True)
  np.savetxt(f'imp{n}-{m}.txt',R)
  H.setdata(R)
if __name__=='__main__': main(int(sys.argv[1]))

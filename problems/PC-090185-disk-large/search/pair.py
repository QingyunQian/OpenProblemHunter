from replay import *
from refine import exact_diff
def main():
 n=10000
 data=np.loadtxt('p10000.txt');a=np.loadtxt('n10000.txt')
 H.setdata(a)
 ids=[6824,6816,6832,6815]
 c,start=starts(ids,3)
 for j,(m,h,s) in enumerate(SMALL+[(1620,800,290),(2340,870,325)]):
  e,i,y=H.prepare(m,c,h)(start,s);r=H.pts.copy();r[i]=y
  print(t(),'pair',m,e,exact_diff(data,r),flush=True)
  if j==0:start=dict(zip(i,y))
  else:
   H.setdata(r);start={}
   np.savetxt(f'second-{m}.txt',r)
if __name__=='__main__':main()

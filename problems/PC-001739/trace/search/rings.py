import numpy as np
from scipy.optimize import root
from scipy.spatial import ConvexHull
from math import *
def directions(m,t):
 v=[[0,0,1]]
 for i,b in enumerate(t):
  for j in range(m if i<len(t)-1 else m//2):
   a=(2*j+i%2)*pi/m
   v.append([sin(b)*cos(a),sin(b)*sin(a),cos(b)])
 return np.array(v)
def solve(m,n):
 def rad(t):
  vv=directions(m,np.r_[t,pi/2]);ds=[]
  for i in range(n):
   p=vv[0] if not i else vv[1+(i-1)*m]
   v=vv[1+i*m]
   w=vv[(1+i*m+(1 if i%2==0 else m-1))%len(vv)] if i else vv[2]
   if i==n-1 and i%2==1:w=-vv[-1]
   if i%2==0 and i:w=vv[2+i*m]
   normal=np.cross(v-p,w-p);ds.append(abs(p@normal)/np.linalg.norm(normal))
  return np.array(ds)
 res=root(lambda t:np.diff(rad(t)),np.arange(1,n)/n*pi/2)
 v=directions(m,np.r_[res.x,pi/2])
 eta=min(-ConvexHull(np.r_[v,-v]).equations[:,3])
 print(m,n,len(v),round(eta,7),round(.4916/eta**3,6),res.x.round(5),flush=True)
 np.savetxt(f'r{m}x{n}',np.r_[res.x,pi/2])
if __name__=='__main__':
 for n in [4,5,6,7]:
  for m in [16,18,20,22,24,26,28,32]:solve(m,n)

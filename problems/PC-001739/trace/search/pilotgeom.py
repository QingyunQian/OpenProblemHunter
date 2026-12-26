from trialgeo import *
from itertools import combinations
Is=np.array([np.roll([0,x,y*phi],k)for x in (1,-1)for y in (1,-1)for k in range(3)])
Is/=np.linalg.norm(Is[0])
pairs=[(i,j) for i,j in combinations(range(12),2)if Is[i]@Is[j]>.4]
tri=[(i,j,k)for i,j,k in combinations(range(12),3)if (i,j)in pairs and (j,k)in pairs and (i,k)in pairs]
Hs=np.array([u(Is[i]+Is[j])for i,j in pairs]);Ds=np.array([u(Is[list(row)].sum(axis=0))for row in tri])
def make(t):
 Xs=np.array([u((1-t)*d+t*Is[i])for d,tr in zip(Ds,tri)for i in tr])
 return np.r_[Is,Hs,Ds,Xs]
def g(L=60,F=48,n=70):
 V=make(.513);W=make(.530)
 T=np.pi*(np.arange(n)+.5)/2/n
 r=np.sin(T);z=np.cos(T)
 shape=.97926*np.hypot(1.005*r,.9998*z)
 base=.97914
 j=np.arange(F)*np.pi*2/F;c=np.cos(j);s=np.sin(j)
 best=np.ones(n)
 for i in range(L+1):
  for l in range(L+1-i):
   axis=u(i*I+l*D+(L-i-l)*H)
   X=u(np.cross([0,0,1],axis));Y0=np.cross(axis,X)
   # all extrema considered
   m=np.c_[axis,X,Y0]
   f=np.stack([np.repeat(z,F),np.outer(r,c).ravel(),np.outer(r,s).ravel()])
   val=np.minimum((V@m)@f,(W@m)@f).max(axis=0)
   best=np.minimum(best,np.maximum(val,base).reshape(n,F).mean(axis=1))
   if i==0 and l==3:print('test',np.round(best[::10],6),flush=True)
  if i%10==0:print(i,(best-shape)[T>.18].min(),T[np.argmin(np.where(T>.18,best-shape,1))],flush=True)
 print([(round(x,2),round(y-z,5))for x,y,z in zip(T[::4],best[::4],shape[::4])])
g(18,48,60)

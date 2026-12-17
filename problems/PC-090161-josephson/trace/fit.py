import numpy as np, itertools
from lp import calc
from scipy.optimize import linprog
from scipy.signal import find_peaks
a=np.arange(3.,85.01,.005)
r=np.arange(1.,86,2)[:,None]
x=np.maximum(0,(a*a-r*r)/(a*a+r*r))
T=x**2; m1=T.sum(0); m2=(T*T).sum(0)
def rows(mode=1):
 for H in [1,3]:
  for R in itertools.combinations(range(7 if H==1 else 11,26,2),2):
   R=np.array(R)
   for k1 in [1.,.5,.2,2.,5.]:
    k=np.array([min(1.,1./k1),min(1.,k1)])
    for q,t in [(0,0),(.8,.07),(.85,.10),(.80,.12),(.94,.035),(.9,.055)]:
     b,L=calc(R,k,q,t,H)
     if b>(.795 if H==1 else .64): continue
     for cap in [0.0003,0.0006,0.001,0.0015,0.002,0.003,0.005]:
      yield (H,R,k,q,t,b,L,cap)
def solve(rows,budget=.67):
 R=np.array([z[1] for z in rows]);k=np.array([z[2] for z in rows])
 A2=np.zeros((13,len(rows)))
 for i,(H,Ri,ki,q,t,b,L,cap) in enumerate(rows):A2[Ri//2,i]=ki
 H,_,_,_,_,b,L,M=[np.array(z) for z in zip(*rows)]
 def mat(ind):
  arr=a[ind,None]
  return np.minimum(M,k[None,:,:]*T[(R//2)[None,:,:],ind[:,None,None]] if False else 0) if False else np.minimum(M[None,:,None],k[None,:,:]*T[R//2,ind[:,None,None]]).sum(2)-np.minimum(M,L*np.maximum(0,(arr-H)/(arr+H)-b)**2)
 ind=find_peaks(m2-.7235*m1)[0][:15]
 for iteration in range(10):
  B=np.c_[np.r_[mat(ind)*1000,A2],np.r_[-m1[ind],np.zeros(13)]]
  obj=linprog(np.r_[np.zeros(len(rows)),1],A_ub=B,b_ub=np.r_[(.7233*m1[ind]-m2[ind])*1000,np.full(13,budget)],bounds=[(0,None)]*len(rows)+[(-1,None)],method='highs-ds')
  if not obj.success: print(obj.message);return
  C=.7233+obj.fun/1000; f=m2-C*m1; chosen=[]
  for i in np.flatnonzero(obj.x[:-1]>1e-8):
   h,nodes,ks,q,t,b0,c,d=rows[i]
   f+=obj.x[i]*(np.minimum(d,ks[:,None]*T[nodes//2]).sum(0)-np.minimum(d,c*np.maximum(0,(a-h)/(a+h)-b0)**2))
   chosen.append((h,nodes.tolist(),ks.tolist(),q,t,d,round(float(obj.x[i]),7)))
  peaks=find_peaks(f)[0];print(iteration,len(ind),C,1.5*C-1,f.max(),a[f.argmax()])
  if f.max()<1e-9:break
  ind=np.unique(np.r_[ind,peaks[f[peaks]>1e-9]])
 print(*chosen,sep=',\n')
 return chosen
if __name__=='__main__':
 for hh in [1,3]:
  chosen=solve([z for z in rows() if z[0]<=hh])
  open(f'rows{hh}.txt','w').write(repr(chosen))

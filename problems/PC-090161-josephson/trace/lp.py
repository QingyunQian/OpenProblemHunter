import numpy as np, itertools
from scipy.optimize import linprog
a=np.unique(np.r_[np.arange(3,31,.025),np.arange(31,91,.08)])
r=np.arange(1.,92,2)[:,None]
x=np.maximum(0,(a*a-r*r)/(a*a+r*r))
T=x**2; m1=T.sum(0); m2=(T*T).sum(0)
def calc(R,k,q,t,H=1):
 v=(R-H)/(R+H)
 b=v.prod()*(1+t*t/(1-q*q))
 p=np.abs((1-v*v)*v.prod()/v*(1-t*v/(1-q*v))**2)
 for i in range(len(v)):
  for j in range(len(v)):
   if i!=j:p[i]*=(1-v[i]*v[j])/abs(v[i]-v[j])
 return b,1/(p**2/k).sum()
def rows():
 for H in [1]:
  for R in itertools.chain(itertools.combinations(range(7,26,2),2),itertools.combinations(range(7,26,2),3)):
   R=np.array(R)
   for kr in ([1,1],[1,.35],[1,.1],[.5,1]) if len(R)==2 else ([1,1,1],[1,1,.25],[1,.5,.1]):
    k=np.array(kr)
    for q,t in [(0,0),(.8,.07),(.9,.075),(.85,.115)]:
     b,L=calc(R,k,q,t,H)
     if b>.862:continue
     for cap in [0.0002,0.0005,0.001,0.002,0.004,0.008]:
      # remove almost useless
      if L*(max(0,.71-b))**2<.06*cap and b>.76 and t>.05:continue
      yield (H,R,k,q,t,b,L,cap)
def solve(rows):
 col=[]
 for H,R,k,q,t,b,L,cap in rows:
  col.append(np.minimum(cap,k[:,None]*T[R//2]).sum(0)-np.minimum(cap,L*np.maximum(0,(a-H)/(a+H)-b)**2))
 A=np.array(col).T
 A2=np.zeros((13,len(rows)))
 for i,(_,R,k,q,t,b,L,cap) in enumerate(rows):A2[R//2,i]=k+2*cap
 # select peak regions
 ind=m2-.7233*m1>-.004
 mat=np.c_[np.r_[A[ind]*1000,A2],np.r_[-m1[ind],np.zeros(13)]]
 obj=linprog(np.r_[np.zeros(len(rows)),1],A_ub=mat,b_ub=np.r_[(.7233*m1[ind]-m2[ind])*1000,np.full(13,.71)],bounds=[(0,None)]*len(rows)+[(-1,None)],method='highs')
 print(obj.message,len(rows))
 if not obj.success:return
 C=.7233+obj.fun/1000
 print(C,1.5*C-1,(m2-C*m1+A@obj.x[:-1]).max())
 for i,s in enumerate(obj.x[:-1]):
  if s>1e-6:
   H,R,k,q,t,b,L,M=rows[i]; print(H,R,k,q,t,'b,L',round(b,5),round(L,5),'cap',M,'scale',round(s,7))
if __name__=='__main__':solve(list(rows()))

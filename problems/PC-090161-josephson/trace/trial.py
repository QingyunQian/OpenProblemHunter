from fit import *
def more():
 for H in [1,3,5]:
  for n in [2,3,4]:
   if H>1 and n>2:continue
   for R in itertools.combinations(range(7 if H==1 else (11 if H==3 else 17),30,2),n):
    if n>2 and (R[0]>11 or R[-1]<17 or min(np.diff(R))<4):continue
    if n==4 and (R[0]>9 or R[1]>15):continue
    R=np.array(R)
    for kr in ([[1,1],[1,.3],[1,.1],[.5,1],[.2,1]] if n==2 else ([[1,1,1],[1,.4,.2],[.5,1,.3],[1,1,.2]] if n==3 else [[1,1,1,1],[1,1,.5,.2]])):
     k=np.array(kr)
     for q,t in [(0,0),(.8,.07),(.85,.115),(.9,.075),(.92,.055),(.75,.13)]:
      b,L=calc(R,k,q,t,H)
      if b>(.78 if H==1 else .65) or L<.025:continue
      for cap in [0.0002,0.0005,0.001,0.0015,0.0025,0.004]:
       if max(cap/k)>.019:continue
       yield (H,R,k,q,t,b,L,cap)
import inspect
body=inspect.getsource(solve).replace('zeros((13','zeros((15').replace('np.zeros(13)','np.zeros(15)').replace('np.full(13','np.full(15').replace('R=np.array([z[1] for z in rows]);k=np.array([z[2] for z in rows])','R=np.array([np.pad(z[1],(0,4-len(z[1])),constant_values=1) for z in rows]);k=np.array([np.pad(z[2],(0,4-len(z[2]))) for z in rows])').replace('[:15]','[:18]').replace('range(10)','range(7)')
body=body.replace('np.array(z) for z in zip(*rows)','np.array(z) if i not in [1,2] else None for i,z in enumerate(zip(*rows))')
exec(body)
data=list(more())
print(len(data))
chosen=solve(data,.68)
open('multi.txt','w').write(repr(chosen))

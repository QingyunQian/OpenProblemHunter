from scipy.optimize import linprog
import numpy as np,sys,math,time
def reps(m):
 s=set();out=[]
 for i in range(1<<m):
  if i in s:continue
  x=i
  for j in range(2*m):
   s.add(x);x=x//2+((1-x%2)<<(m-1))
  out.append(i)
 return (np.array(out)[:,None]>>np.arange(m)&1)*2.-1
def run(m):
 b=reps(m);h=m//2;phi=np.arange(m)*np.pi/m
 ind=np.indices((m,m,m)).sum(axis=0)
 mat=np.eye(h+1)[:,:h][np.minimum(ind%m,m-ind%m)]*np.sign(np.cos(ind*np.pi/m))[...,None]
 Q=(np.cos(phi)[:,None]*mat[:,0,0]).sum(axis=0)*m*m
 P=np.einsum('ijku,ai->ajku',mat,b)
 A={};print(m,len(b),Q)
 c=np.cos(phi[:h]);t0=time.monotonic()
 for t in range(80):
  U=(P@c).reshape(len(b),m,m)
  peaks=[];mx=0
  for l in range(0,len(b),64):
   y=U[l:l+64]@b.T
   val=np.abs(y).sum(axis=1)
   pos=val.argmax(axis=1)
   for a,x in enumerate(pos):
    w=val[a,x];mx=max(mx,w)
    if t==0 or w>1+1e-8:
     z=np.sign(y[a,:,x]);z[z==0]=1
     row=tuple(np.einsum('jku,j,k->u',P[l+a],z,b[x]).astype(int));A[row]=1
  print(t,len(A),mx/(Q@c),time.monotonic()-t0,flush=True)
  if t and mx<=1+1.e-8:break
  sol=linprog(-Q,A_ub=np.array(list(A)),b_ub=np.ones(len(A)),bounds=(-1.,1.),method='highs')
  c=sol.x
 from fractions import Fraction as F
 from math import lcm
 cc=[F(float(x)).limit_denominator(10**8)for x in c]
 den=lcm(*[x.denominator for x in cc])
 print('WITNESS',m,[int(x*den)for x in cc],den)
for m in sys.argv[1:]:run(int(m))

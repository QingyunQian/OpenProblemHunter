import numpy as np, itertools, time
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from collections import Counter
# vector of unknowns U0=U1=0, U2,U3,U4 are affine on [-1,1]^4
vertices=np.array(list(itertools.product([-1.,0.,1.],repeat=4)))
X=np.c_[np.ones(len(vertices)),vertices]
Pairs=np.array([(i,j) for i,j in itertools.combinations(range(5),2) if j>=2])
a,b=Pairs.T
inc=np.eye(5)[a]-np.eye(5)[b]
inc3=inc[:,2:]
# C_y=-1 rescale by max ratio
def setup(lo,hi):
 m=(lo+hi)*.5; h=(hi-lo)*.5
 V=np.zeros((5,2,5))
 V[:,:,0]=np.array([[0,-1],[0,1],[5,0],m[:2],m[2:]])
 for i in range(4):V[i//2+3,i%2,1+i]=h[i]
 D=V[a]-V[b]
 # product of d and an affine unknown, as degree 2 Bernstein coefficients
 M=D@X.T
 Z=M[:,:,:,None]*X
 for i in range(1,5):Z[:,:,:,i]-=D[:,:,i,None]*(vertices[:,i-1]==0)
 sq=np.einsum('invl,inl->iv',Z,D)
 return Z,sq
def solve(lo,hi,target):
 Z,sq=setup(lo,hi)
 good=sq.min(1)>1e-9
 B=np.einsum('ij,invk->ivjnk',inc3[good],Z[good]).reshape(-1,30)
 # maximizing work with all y coefficients of C but constant=0
 b=np.tile(sq[good].ravel(),2)
 A=csr_matrix(np.vstack((B,-B)))
 Aeq=np.kron(inc3[~good],np.eye(10)) if not good.all() else None
 beq=np.zeros(len(Aeq)) if Aeq is not None else None
 lim=[(-100,100)]*30
 lim[6:10]=[(0,0)]*4
 z=linprog(np.eye(30)[5],A,b,Aeq,beq,bounds=lim,method='highs-ds',options={'presolve':False,'primal_feasibility_tolerance':1e-9})
 if not z.success:raise ValueError(z.message)
 if -2*z.fun>target+2e-7:
  return -2*z.fun,z.x
 return -2*z.fun,None
def test(T=43.545,limit=1000,output='proof.log'):
 q=[(np.array([0,-2,0,-2.]),np.array([5,2,5,2.]),'')]
 st=time.time()
 ctr=Counter()
 with open(output,'w') as f:
  for n in range(limit):
   if not q:break
   lo,hi,path=q.pop()
   if lo[0]>=hi[2] or lo[1]>=0:continue
   if n%100==0:print(n,len(q),len(path),lo,round(time.time()-st,2),ctr,flush=True)
   val,y=solve(lo,hi,T)
   if y is not None:
    ctr[len(path)]+=1
    print(path,val,*y,file=f)
   else:
    if len(path)>56:print('failed',path,lo,hi,val);break
    d=len(path)%4
    mid=(lo[d]+hi[d])/2
    l=lo.copy(); l[d]=mid
    u=hi.copy(); u[d]=mid
    q.extend([(lo,u,path+'0'),(l,hi,path+'1')])
  print(n,len(q),ctr,time.time()-st)
if __name__=='__main__':test()

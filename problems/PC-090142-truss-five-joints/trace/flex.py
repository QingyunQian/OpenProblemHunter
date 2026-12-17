from dual import *
def compact(lo,hi,target,omit=-1):
 Z,sq=setup(lo,hi)
 good=sq.min(1)>1e-12
 B=np.einsum('ij,invk->ivjnk',inc3[good],Z[good]).reshape(-1,30)
 # eliminate via SVD if collapsed? avoid
 b=sq[good].ravel()
 active=(mask & (np.arange(9)[:,None]!=omit))[good].ravel()
 B=B[active];b=b[active]
 A=csr_matrix(np.vstack((B,-B)))
 Aeq=np.kron(inc3[~good],np.eye(10)) if not good.all() else None
 beq=np.zeros(len(Aeq)) if Aeq is not None else None
 lim=[(-60,60)]*30
 lim[5]=(-target/2,-target/2)
 lim[6:10]=[(0,0)]*4
 z=linprog(np.zeros(30),A,np.tile(b,2),Aeq,beq,bounds=lim,method='highs-ds',options={'presolve':False,'primal_feasibility_tolerance':1e-9,'simplex_dual_edge_weight_strategy':'dantzig'})
 if not z.success:return None
 return z.x
mask=np.ones((9,81),bool)
for i,(e,f) in enumerate(Pairs):
 for v in range(4):
  if v//2+3 not in (e,f):mask[i]&=vertices[:,v]!=0
if __name__=='__main__':
 print(mask.sum())
 st=time.time()
 for n in range(200):
  sol=compact(np.array([2,-1,3.5,.95]),np.array([2.06,-.95,3.55,1]),43.57909)
 print(time.time()-st,sol)

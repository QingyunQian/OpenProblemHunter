from tri import *
def group(i,typ):
 return np.unique(np.vstack([(1-t)/8]+[vertices(1,perm) for perm in it.permutations(range(4)) if perm[typ]==i]),axis=0)
labels=[(i+1,j,k) for i in range(3) for j,v in enumerate([one,*A.T]) for k,w in enumerate([one,*C.T]) if not ((j==0 and k==i+1) or (j==i+1 and k==0) or (j*k>0 and len({i+1,j,k})==3))]
def dual(P,Q):
 M=np.array([np.outer(u,v).ravel() for u,v in it.product(P,Q)])
 L=np.vstack([np.c_[-E[:64].T,Z.T,-Z.T], np.c_[M,np.zeros((len(M),len(Z)*2))]])
 w=spo.linprog(np.r_[np.zeros(64),np.ones(len(Z)*2)],A_ub=L,b_ub=np.r_[-y,9*np.ones(len(M))],bounds=[(None,None)]*64+[(0,None)]*len(Z)*2,method="highs")
 if w.success:
  r=w.x[64:64+len(Z)]-w.x[64+len(Z):]
  from fractions import Fraction
  print('one',w.fun,[(z,str(Fraction(float(x)).limit_denominator(10000))) for z,x in zip(labels,r) if abs(x)>1e-7])
 else: print('no')
if __name__=='__main__':
 print(b)
 for i in [3,2]: dual(group(3,0),group(i,3))

import numpy as np
from scipy.linalg import solve_triangular
def stable(d,n,k):
    rng=np.random.default_rng(k)
    # cofactor-biased QR in the frame of the first d contacts
    vals=[]
    for i in range(n):
        U=np.triu(rng.standard_normal((d,d)),1)
        np.fill_diagonal(U,np.sqrt(rng.chisquare(np.arange(d+1,1,-1))))
        y=rng.standard_normal(d)
        y/=np.linalg.norm(y)
        f=np.r_[np.abs(solve_triangular(U,y))*np.linalg.norm(U,axis=0),1.]
        f*=(d+1)/np.sum(f)
        vals.append([d*f.min(),(f<.1).mean(),(f<1/d).sum(),(f<3/d).sum()])
    a=np.array(vals)
    print(d,n,'means',a.mean(0),'P[d*min>1 or >3]',*(np.mean(a[:,0]>z) for z in (1,3)),'count-var',a[:,2:].var(0),flush=True)
for d in [3,8,20,50]:
    stable(d,1200,200+d)

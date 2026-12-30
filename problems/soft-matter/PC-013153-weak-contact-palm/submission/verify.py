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
for d in [3,10,32,96]:
    stable(d,16000,301+d)
print("Poisson limits",2/np.pi,np.exp(-np.array([1,3])*2/np.pi))
# direct 3D Palm weighting without QR bias
rng=np.random.default_rng(135)
X=rng.normal(size=(180000,3,4))
X/=np.linalg.norm(X,axis=1,keepdims=True)
D=np.concatenate([X,np.ones((len(X),1,4))],axis=1)
weights=np.abs(np.linalg.det(D))
f=np.linalg.inv(D)[:,:,3]*4
w=weights*(f.min(1)>0)
print("3D direct",np.average(3*f.min(1),weights=w),np.average(3*f.min(1)>1,weights=w))
for d in [3,4,8,16,32]:
    v=np.ones(d)/np.sqrt(d)
    eq=(np.eye(d)-np.outer(v,v))*np.sqrt(d/(d-1))
    for eps in [0,1e-6,.01]:
        X=np.column_stack([v,np.sqrt(1-eps**2)*eq-eps*v[:,None]])
        C=[]
        for j in range(1,d+1):
            A=X[:,:j]
            y=np.linalg.solve(A.T@A,np.ones(j))
            assert np.min(y)>0
            C.append(A@(y/y.sum()))
        vol=np.linalg.slogdet(np.column_stack(C))
        assert vol[0]!=0
        f=np.linalg.solve(np.vstack([X,np.ones(d+1)]),np.eye(d+1)[-1])
        assert np.allclose(f[0],eps/(1+eps))
        if eps==0:print('flag d, log determinant',d,vol[1])

"""Each test only needs a sign null WITHIN one energy window.
Samples are independent. Windows in the same sample can be dependent.
"""
from window import *
tests=[(1,8),(1,4),(0,4),(2,8)]
theta=np.array([.05,.1,.2,.4])
def fresh(seed):
    n=12
    sz,c,X,Y=model(n)
    h=np.random.default_rng(seed).uniform(-.6,.6,n)
    E,Q=np.linalg.eigh((X+sp.diags(sz@h)).toarray())
    D=len(E)
    de=(E[3*D//5]-E[2*D//5])/(3*D//5-2*D//5)
    ids=np.arange(D//4,3*D//4)
    V=Q[:,ids]
    e=E[ids]
    obs=[V.T@((sz@c)[:,None]*V),V.T@((Y+sp.diags(sz@(c*h)))@V),V.T@(sz[:,n//2,None]*V)]
    rows=[]
    for k,(j,w) in enumerate(tests):
        B=obs[j]
        np.fill_diagonal(B,0)
        idx=np.floor((e-e.min())/(de*w))
        for u in np.unique(idx):
            i=np.flatnonzero(idx==u)
            if len(i)<4:continue
            A=B[np.ix_(i,i)]
            x,b=signstat(A)
            var=8*signstat(A*A)[0]
            assert var>0
            rows.append((seed,k,u,len(i),x,b,var))
    return rows
def summarize2():
    a=np.load("within.npz")["rows"]
    es=[]
    assert np.all(np.isfinite(a)) and np.all(a[:,-1]>0)
    for k,pair in enumerate(tests):
        factors=[]
        for s in range(935000,935300):
            b=a[(a[:,0]==s)&(a[:,1]==k)]
            if len(b)==0:
                factors.append(np.ones_like(theta))
                continue
            T=b[:,4]/np.sqrt(b[:,6])
            factors.append(np.mean((1+theta*T[:,None])**2/(1+theta**2),axis=0))
        E=np.prod(factors,axis=0).mean()
        es.append(E)
        print('observable %d width %d blocks %d e %.6g four-test bound %.6g'%(*pair,np.sum(a[:,1]==k),E,min(1.,4/E)))
    print('mean e %.6g global bound %.6g'%(np.mean(es),min(1.,1/np.mean(es))))
if __name__=="__main__":
    if not Path("within.npz").exists():
        with Pool(5) as pool:
            rows=pool.map(fresh,range(935000,935300))
        np.savez_compressed("within.npz",rows=np.vstack(rows))
    summarize2()

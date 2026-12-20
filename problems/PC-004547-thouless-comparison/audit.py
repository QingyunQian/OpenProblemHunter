"""Check the within-window results by a distinct-vertex expansion.
Use a fresh diagonalization driver and reconstruct energy waves bond by bond
from basis configurations. Test sub-blocks for all 300 seeds.
"""
from within import *
from scipy.linalg import eigh
def vertex_sum(A):
    # One opposite pair i<j. Sum products over k<l of A_ik A_kj A_il A_lj.
    # Each undirected cycle is counted twice from its opposite pairs.
    p,q=np.triu_indices(len(A),1)
    u=A[p,:]*A[q,:]
    def positive_or_signed(v):
        return np.sum(v[:,1:]*np.cumsum(v,axis=1)[:,:-1])
    return 4*positive_or_signed(u),32*positive_or_signed(u*u)
def check(seed):
    n=12
    sz,c,X,Y=model(n)
    h=np.random.default_rng(seed).uniform(-.6,.6,n)
    H=X.toarray()
    ii,jj=np.nonzero(np.triu(H,1))
    left=(sz[ii]!=sz[jj]).argmax(1)
    weights=(c[left]+c[left+1])*.5
    M=np.zeros_like(H)
    M[ii,jj]=M[jj,ii]=weights*.5
    np.fill_diagonal(M,((sz[:,1:]*sz[:,:-1])@((c[:-1]+c[1:])*.5))+(sz*h)@c)
    np.fill_diagonal(H,H.diagonal()+sz@h)
    E,Q=eigh(H,driver="evr")
    D=len(E)
    de=(E[3*D//5]-E[2*D//5])/(3*D//5-2*D//5)
    V=Q[:,D//4:3*D//4]
    e=E[D//4:3*D//4]
    R=[V.T@((sz@c)[:,None]*V),V.T@M@V,V.T@(sz[:,6,None]*V)]
    rows=[]
    for k,(j,w) in enumerate(tests):
        idx=np.floor((e-e[0])/(w*de))
        for u in np.unique(idx):
            i=np.flatnonzero(idx==u)
            if len(i)<4:continue
            A=R[j][np.ix_(i,i)]
            np.fill_diagonal(A,0.)
            x,v=vertex_sum((A+A.T)*.5)
            rows.append((seed,k,u,len(i),x,v))
    return rows
def cross():
    with Pool(5) as pool:
        b=np.vstack(pool.map(check,range(935000,935300)))
    a=np.load('within.npz')['rows']
    assert np.array_equal(a[:,:4],b[:,:4])
    t=a[:,4]/np.sqrt(a[:,6])
    u=b[:,4]/np.sqrt(b[:,5])
    print("same windows",len(a),"max change in standardized cycle",abs(t-u).max())
    assert abs(t-u).max()<1.e-4
    for k in range(4):
        r=b[:,1]==k
        v=u[r]
        g=b[r,0].astype(int)-935000
        count=np.bincount(g,minlength=300)
        assert (count>0).all()
        ans=0.
        for lam in theta:
            y=np.bincount(g,weights=(1+lam*v)**2)
            ans+=np.exp(np.sum(np.log(y/count/(1+lam**2))))/len(theta)
        print(k,'e %.7g'%ans)
if __name__=="__main__":cross()

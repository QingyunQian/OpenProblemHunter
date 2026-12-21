"""Numerical search only. An exact check is required to accept any candidate."""
import numpy as np
from exact import mix,reduce_rows
from ast import literal_eval
import sys
def valid(M,w,T):
    n=len(w)
    j=max(range(n),key=lambda i:abs(w[i]))
    if w[j]<0:w=[-x for x in w]
    U=[[int(x)*w[j] for x in r] for r in T]
    U[j]=[-sum(w[i]*int(T[i][b]) for i in range(n) if i!=j) for b in range(n-1)]
    if any(min(r)<0 for r in U):return False
    r,piv=reduce_rows([a+b for a,b in zip(U,M)],n-1)
    return len(piv)==n-1 and all(x>=0 for a in r for x in a[n-1:]) and not any(r[-1])

def seek(M,w,rng,ntry=8):
    n=len(w)
    A=np.array(M,dtype=float)/float(sum(M[0]))
    D,V=np.linalg.eigh(A)
    B=V[:,1:]*np.sqrt(np.maximum(0,D[1:]))
    if V[0,-1]<0:B[:,-1]*=-1
    Z=np.ones(n-1)/np.sqrt(n-1);Z[-1]-=1
    Q=np.eye(n-1)-2*np.outer(Z,Z)/(Z@Z)
    for j in range(ntry):
        if j:
            U=np.linalg.qr(rng.normal(size=(n-2,n-2)))[0]
            Q[:-1]=U@Q[:-1]
        for k in range(130):
            R=B@Q
            if R.min()>1e-7:
                if D[1]<1e-10:
                    x=np.array(w,float);x=x/np.linalg.norm(x)
                    V0=np.column_stack((B,x))
                    a,b,c=np.linalg.svd(V0,full_matrices=True)
                    missing=a[:,b<1e-7]
                    if missing.size:
                        R=R+R.min()*.08*missing@Q[:missing.shape[1]]
                T=np.rint(R*10**13).astype(np.int64).tolist()
                if valid(M,w,T):return T
            u,sv,v=np.linalg.svd(B.T@np.maximum(R,.024/(1+k*.03)))
            Q=u@v
    return None

if __name__=='__main__':
    rng=np.random.default_rng(548)
    total=0;fail=0
    with open(sys.argv[2],'w')as f,open(sys.argv[3],'w')as bad:
        for line in open(sys.argv[1]):
            g=literal_eval(line)
            M,w=mix(g)
            T=seek(M,w,rng,int(sys.argv[4]))
            total+=1
            if T is None:
                print(g,file=bad,flush=True)
                fail+=1
            else:print((g,T),file=f)
            if total%200==0:print(total,fail,flush=True)
    print('total, failures',total,fail)

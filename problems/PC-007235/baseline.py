# SPDX-License-Identifier: Apache-2.0
from verify import np, pi, lattice, polar, direct, bare, e
for d in [2,3]:
    n=9
    k=2*pi*np.arange(-4,5)/n
    a=polar(lattice(d,k))
    v=np.array([[1,0,0],[0,1,0],[1,1,1],[-1,2,1]],float)[:,:d]
    v/=np.linalg.norm(v,axis=1)[:,None]
    q=np.vstack([r*v for r in [.025,.08,.19]])
    out=[]
    for r in q:
        w=np.array([1.])
        for u in r:
            t=(u-k)/(2*pi)
            w=np.kron(w,np.sinc(n*t)/np.sinc(t))
        out.append(-np.outer(e,e)*(w@a))
    V=bare(q,False)
    result=np.linalg.solve(np.eye(2)-V@np.array(out),V)
    print(d,n,abs(result-direct(q)).max())

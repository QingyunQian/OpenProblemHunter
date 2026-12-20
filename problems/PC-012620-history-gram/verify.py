# SPDX-License-Identifier: Apache-2.0
"""Re-use the same two dense unitaries for the entire history tree."""
import numpy as np
from scipy.linalg import qr
from scipy.stats import kstest

def haar(d,rng):
    q,r=qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)),mode="economic")
    z=r.diagonal()
    return q*(z/abs(z))

class Histories:
    def __init__(self,d,p,a,seed):
        self.d=d
        self.m0=1-p*a*a/(1-p)
        self.sw=a*a
        self.stay=(p/(1-p))**2*a*a
        rng=np.random.default_rng(seed)
        self.W=[haar(d,rng),haar(d,rng)]
        b=p*(1+a*(-1.)**np.arange(d))
        s,c=np.sqrt(b),np.sqrt(1-b)
        self.D=[[c,-s],[s,c]]
        self.root=np.eye(d,1,dtype=complex)
    def tree(self,L):
        # Time order is lexicographic, the last prior bit has stride one.
        vec=self.root
        for j in range(L+1):
            nxt=np.empty((self.d,2*vec.shape[1]),complex) if j<L else np.empty_like(vec)
            for a in range(2):
                y=self.W[a]@vec[:,a::2]
                for x in (range(2) if j<L else [0]):
                    v=self.D[x][a][:,None]*y
                    w=np.linalg.norm(v,axis=0)
                    assert np.all(w>0)
                    if j<L:
                        nxt[:,2*a+x::4]=v/w
                    else:
                        nxt[:,a::2]=v/w
            vec=nxt
        return vec
    def direct(self,L,Y):
        d=self.d
        U=np.block([[self.D[x][a][:,None]*self.W[a] for a in (0,1)] for x in (0,1)])
        assert np.linalg.norm(U.conj().T@U-np.eye(2*d))<2e-11
        rng=np.random.default_rng(92)
        for j in rng.integers(2**L,size=12):
            seq=format(j,"0%db"%L)+"0"
            v=np.r_[self.root[:,0],np.zeros(d)]
            for bit in seq:
                u=U@v
                v=u.copy()
                v[d:] = 0 if bit=="0" else u[d:]
                v[:d] = 0 if bit=="1" else u[:d]
            assert np.linalg.norm(v[:d]/np.linalg.norm(v)-Y[:,j])<1.e-11
    def F2(self,suffix):
        t=suffix+"0"
        return self.m0+sum(self.stay if x==y else self.sw for x,y in zip(t,t[1:]))

def comparison(H,L,Y,seed):
    rng=np.random.default_rng(seed)
    d=H.d
    def pair(a,b):
        return np.concatenate([np.einsum("ij,ij->j",Y[:,x].conj(),Y[:,y])
                         for x,y in zip(np.array_split(a,100),np.array_split(b,100))])
    def indices(suffix):
        r=len(suffix)
        a,b=rng.integers(2**(L-r-1),size=(2,18000))
        return (2*a<<r)+int(suffix or "0",2),((2*b+1)<<r)+int(suffix or "0",2)
    for suffix in ["","0000","0101","1100","010101"]:
        a,b=indices(suffix)
        obs=pair(a,b)*np.sqrt(d)
        m=H.F2(suffix)
        q=obs/np.sqrt(m)
        v=abs(q)**2
        print("suffix",suffix or "-","F2 %.7f observed %.7f meanMag %.5f norm4 %.5f KS %.5f"%
              (m,np.mean(abs(obs)**2),abs(np.mean(q)),np.mean(v*v),kstest(v,"expon").statistic))
        if d>=256:
            assert abs(v.mean()-1)<.12 and abs(q.mean())<.07
    a,b=indices("0")
    x,y=pair(a,b),pair(a+1,b+1)
    corr=(x@y.conj())/np.linalg.norm(x)/np.linalg.norm(y)
    theory=-H.m0/np.sqrt(H.F2("0")*H.F2("1"))
    print("sibling corr theory %.6f measured %.6f%+.6fi"%(theory,corr.real,corr.imag))
    assert abs(corr-theory)<.08
    if H.sw==0:
        assert np.linalg.norm(x+y)<1.e-12*np.sqrt(len(x))
    return None

if __name__=="__main__":
    for d,L,a in [(64,7,.7),(128,12,.7),(256,12,.7),(512,12,.7),(256,12,0.),(256,12,.7/np.sqrt(12))]:
        print("d",d,"N",2**L,"contrast %.6f"%a,flush=True)
        H=Histories(d,.04,a,12620+d)
        Y=H.tree(L)
        H.direct(L,Y)
        # Small nonzero Gram spectrum, equal to that of the frame operator.
        vals=np.linalg.eigvalsh(Y@Y.conj().T)
        print("frame min %.6g max %.6g zero eigenvalues %d"%(vals[0],vals[-1],2**L-d))
        assert vals[0]>1.e-7
        comparison(H,L,Y,d+10)
    print("OK")

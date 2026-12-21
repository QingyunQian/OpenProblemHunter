"""Finite-rectangle regression tests, with no assertion of complete chaos."""
from itertools import product
import numpy as np

rng=np.random.default_rng(9441)
def unitary():
    return np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
def crossing(angle):
    # Through-going labels, i.e. the physical SWAP has been undone.
    U=np.kron(unitary(),unitary())@np.diag(np.exp(1j*angle*np.array([1,-1,-1,1])))@np.kron(unitary(),unitary())
    R=np.einsum('ijkl,abcd->iajbkcld',U.reshape((2,)*4),U.conj().reshape((2,)*4)).reshape((4,)*4)
    for V in (R,R.transpose(0,3,2,1)):
        m=V.reshape(16,16)
        assert np.linalg.norm(m@m.conj().T-np.eye(16))<1e-12
    return R
D=4
vac=np.eye(2).flatten()/np.sqrt(2)
def circuit(R,a,x,y):
    # Advance y rows, each crossing x columns. Rising wires first.
    psi=a
    for _ in range(x-1):
        psi=np.multiply.outer(psi,vac)
    for j in range(y):
        psi=np.multiply.outer(psi,vac)
        for i in range(x):
            p=np.tensordot(R,psi,axes=([2,3],[i,psi.ndim-1]))
            psi=np.moveaxis(p,[0,1],[i,psi.ndim-1])
    mat=psi.reshape(D**x,D**y)
    return np.linalg.svd(mat,compute_uv=False)**2
def spectra(R,a,x,y):
    A=np.einsum('ijkl,j,l->ik',R,vac,vac)
    b=a
    g=[1.]
    for _ in range(y):
        b=A@b
        g.append(float(np.linalg.norm(b)**2))
    q=[g[y]]
    for j in range(1,y+1):
        rank=(D-1)*D**(j-1)
        q.extend([max(0.,g[y-j]-g[y-j+1])/rank]*rank)
    return np.array(sorted(q,reverse=True))
def water(q,m):
    for i in range(m):
        level=(1-q[:i].sum())/(m-i)
        if q[i]<=level+1e-12:
            return np.r_[q[:i],np.full(m-i,level)]
    raise ValueError
def dominates(a,b):
    n=max(len(a),len(b))
    def lorenz(z):
        assert abs(sum(z)-1)<2e-12
        return np.pad(z,(0,n-len(z))).cumsum()
    assert min(lorenz(a)-lorenz(b))>=-3e-12
count=0
for angle in (.0,.07,.25,.49,.78,np.pi/4):
    R=crossing(angle)
    for _ in range(2):
        a=rng.normal(size=4)+1j*rng.normal(size=4)
        a-=vac*(vac@a)
        a/=np.linalg.norm(a)
        saved={}
        for x,y in product(range(1,5),repeat=2):
            p=circuit(R,a,x,y)
            q=spectra(R,a,x,y)
            rank=(D-1)*D**(x-1)
            m=min(len(q),rank)
            assert p[m:].sum()<1e-12
            w=water(q,m)
            dominates(p,w)
            dominates(w,q)
            for key in [(x-1,y),(x,y-1)]:
                if key in saved:
                    dominates(saved[key],p)
                    dominates(p,np.repeat(saved[key]/D,D))
            saved[x,y]=p
            for order in (1.03,1.5,2,3,4.7,8):
                for key in [(x-1,y),(x,y-1)]:
                    if key in saved:
                        slope=np.log(sum(saved[key]**order)/sum(p**order))/(order-1)
                        assert -1e-10<=slope<=np.log(D)+1e-10
                count+=1
print('rectangle spectra',count//6,'moment checks',count)

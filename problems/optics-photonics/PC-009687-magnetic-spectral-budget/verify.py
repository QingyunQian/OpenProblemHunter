"""Check reciprocal spectral completions and the one-line formula."""
import numpy as np

rng=np.random.default_rng(9687)
n,m=5,7
X,Y=rng.normal(size=(n,2)),rng.normal(size=(m,2))
a,b,c=np.linalg.svd(X@Y.T,full_matrices=False)
K=a@c
S=np.block([[np.eye(n),K],[K.T,np.eye(m)]])
U=np.diag(np.r_[np.ones(n),-1j*np.ones(m)])
J=np.diag(np.r_[np.ones(n),-np.ones(m)])
W=U@S@U.conj().T
assert np.linalg.eigvalsh(W).min()>-1e-12
assert np.max(abs(W-J@W.T@J))<1e-13
g=np.r_[X[:,0]+1j*X[:,1],Y[:,0]+1j*Y[:,1]]
f=U@g
best=np.sum(X*X)+np.sum(Y*Y)+2*sum(b)
assert abs(f.conj()@W@f-best)<1e-11
def transfer(z,v=1.7):
    return (v/(v-z)*W+v/(v+z)*W.conj())/2
assert np.max(abs(transfer(0)-np.eye(n+m)))<1e-12
for x in np.linspace(-4,4,71):
    z=x+.17j
    T=transfer(z)
    assert np.max(abs(transfer(-z.conjugate())-T.conj()))<1.e-11
    assert np.max(abs(J@T.T@J-T))<1.e-11
    Z=z*T
    assert np.linalg.eigvalsh((Z-Z.conj().T)/(2j)).min()>-1.e-11
theta=np.linspace(0,2*np.pi,65537)
V=np.array([np.cos(theta),np.sin(theta)])
score=(np.linalg.norm(X@V,axis=0)+np.linalg.norm(Y@V,axis=0))**2
u=V[:,np.argmax(score)]
v=X@u
w=Y@u
a=np.r_[v/np.linalg.norm(v),w/np.linalg.norm(w)]
achieved=abs(a@g)**2
assert 0<=achieved-score.max()<1.e-6 and achieved<best+1.e-12
for _ in range(2000):
    p=rng.normal(size=n)
    q=rng.normal(size=m)
    assert abs(np.r_[p/np.linalg.norm(p),q/np.linalg.norm(q)]@g)**2<=achieved+1.e-6
print("full atom %.12g, rank-one angle grid %.12g, overlap %.12g"%(best,score.max(),achieved))
print("71 upper-half-plane passivity, reality and reciprocity checks passed")

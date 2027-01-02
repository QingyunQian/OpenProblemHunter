"""Check the signed minor rule against the dense parity-twisted adjoint, three modes."""
from itertools import combinations
import numpy as np
from scipy.linalg import expm
from functools import reduce
n=3
d=2**n
I=np.eye(d)
Z=np.diag([1.,-1.])
a=np.array([[0.,1.],[0.,0.]])
P=reduce(np.kron,[Z]*n)
c=np.array([reduce(np.kron,[Z]*i+[a]+[np.eye(2)]*(n-i-1)) for i in range(n)])
cd=c.transpose(0,2,1).conj()
rng=np.random.default_rng(5157)
def random_matrix():
    return (rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))/4
def adj(x):return x.T.conj()
def linear(x,ops):return np.einsum('ij,jab->iab',x,ops)
L,g,t0=random_matrix(),random_matrix(),random_matrix()
h=t0+adj(t0)
D=L@adj(L)
G=g@adj(g)
K=-1j*h-(D+G)/2
H=sum(h[i,j]*cd[i]@c[j] for i in range(n) for j in range(n))
jumps=[P@o for o in list(linear(adj(L),c))+list(linear(g.T,cd))]
def deriv(o):
    v=1j*(H@o-o@H)
    for l in jumps:
        v+=adj(l)@o@l-.5*(adj(l)@l@o+o@adj(l)@l)
    return v
def subsets(s,k=None):
    return [u for j in (range(len(s)+1) if k is None else [k]) for u in combinations(s,j)]
def normal(ci,cj,i,j):
    return reduce(np.matmul,[I]+[cj[b] for b in j]+[ci[a] for a in reversed(i)])
def expand(X,Y,i,j):
    ci=linear(X,c)
    cj=linear(X.conj(),cd)
    res=np.zeros((d,d),complex)
    for U in subsets(list(range(len(i)))):
        for V in subsets(list(range(len(j))),len(U)):
            minor=np.linalg.det(Y[np.ix_([i[a] for a in U],[j[b] for b in V])])
            # Zero-based positions counted from the contraction boundary.
            parity=sum(len(i)-1-a for a in U)+sum(len(j)-1-b for b in V)
            res+=(-1)**parity*minor*normal(ci,cj,[i[a] for a in range(len(i)) if a not in U],
                                               [j[b] for b in range(len(j)) if b not in V])
    return res
t=.27
W=expm(t*np.block([[K,G],[np.zeros_like(K),-adj(K)]]))
X=W[:n,:n]
Y=W[:n,n:]@adj(X)
B=expm(t*np.column_stack([deriv(row.reshape(d,d)).ravel() for row in np.eye(d*d)]))
err=[[],[]]
for i in subsets(list(range(n))):
    for j in subsets(list(range(n))):
        ref=B@normal(c,cd,i,j).ravel()
        err[(len(i)+len(j))%2].append(np.max(np.abs(ref-expand(X,Y,i,j).ravel())))
for label,e in zip(['even','odd'],err):
    assert len(e)==32 and max(e)<2e-12
    print(label,len(e),'products passed, maximum error below 2e-12')
# A single gain jump on site 0 couples the odd example to -c_1.
o=cd[0]@c[1]@c[0]
l=P@cd[0]
assert np.max(np.abs(adj(l)@o@l-.5*(adj(l)@l@o+o@adj(l)@l)+o+c[1]))<1.e-14
print('odd diagonal-gain sign passed')

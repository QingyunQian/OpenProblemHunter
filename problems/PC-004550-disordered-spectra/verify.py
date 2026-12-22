"""Independent construction in the entire Hilbert space and projection."""
import numpy as np
from scipy.sparse import kron,eye,csr_matrix
from itertools import combinations
from chains import realization
I=eye(2)
S=[csr_matrix(x)/2 for x in [[[0,1],[1,0]],[[0,-1j],[1j,0]],[[-1,0],[0,1]]]]
def op(k,A):
    return kron(eye(2**(9-k)),kron(A,eye(2**k)),format='csr')
L=10
sel=[i for i in range(1024) if i.bit_count()==5]
for m,W in [('F',2.02),('H',1.50),('Q',1.02)]:
    rng=np.random.default_rng([914551,10,ord(m),int(round(W*10000)),0])
    h=W*(rng.uniform(-1.,1.,L) if m!='Q' else np.cos(2*np.pi*(np.arange(L)*(np.sqrt(5)-1)/2+rng.uniform())))
    H=sum(h[j]*op(j,S[2]) for j in range(L))
    for d,J in [(1,1),(2,.5 if m=='F' else 0.)]:
        for j in range(L-d):
            for a in S:H=H+J*op(j,a)@op(j+d,a)
    K=H[sel,:][:,sel].toarray()
    assert np.max(abs(K.imag))<1e-13
    a=np.linalg.eigvalsh(K)
    b=realization((m,L,W,0,914551))
    print(m,np.max(abs(a-b)),abs(b.sum()-K.trace()),abs(b@b-np.sum(K.real**2)))
    assert np.max(abs(a-b))<1e-11
# Large fields, lexicographic central four levels and the two-dimensional ratio map.
configs=np.array([[(i>>j)&1 for j in range(10)]for i in sel])
g=np.diff(configs[65:69],axis=0)
print(g)
assert np.array_equal(g,np.array([[0,-1,1,0,0,0,0,0,0,0],[-1,1,0,0,0,0,0,0,0,0],[1,-1,-1,1,0,0,0,0,0,0]]))
A,B,C=g@(3**np.arange(10))
print('gaps and Jacobian magnitude',A,B,C,B/(A*C*C))
assert 0<B<min(A,C)

a,b,c=np.diff(configs[123:127],axis=0)
A,B,C=np.array([a,b,c])@(3**np.arange(10))
assert (A,B,C)==(18,54,9922)
u,v=B*a-A*b,C*b-B*c
assert u[2]*v[0]-u[0]*v[2]!=0 and np.all(v!=0)
print("proper-marginal test",A,B,C,"gradient numerators",u,v)

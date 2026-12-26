"""Projector crossings in S^r, exterior powers and SU(3) adjoint channels."""
import itertools as it
import numpy as np
from scipy.sparse import csr_matrix, eye
from collections import defaultdict

def check(M, N, tol=2e-10):
    error = np.max(np.abs(M-N))
    if not error < tol:
        raise AssertionError(f"max error {error} exceeds tolerance {tol}")

def dim(part, N, k):
    a = np.pi/(N+k)
    part = list(part)+[0]*(N-len(part))
    return np.prod([np.sin((part[i]-part[j]+j-i)*a)/np.sin((j-i)*a)
                    for i,j in it.combinations(range(N), 2)])

def paths(k, m, target=None):
    def walk(p, shape):
        if len(p)==m:
            yield p
            return
        for a in range(3):
            if a and shape[a]==shape[a-1]:
                continue
            t = shape.copy()
            t[a] += 1
            if t[0]-t[2] > k or (target is not None and t[a]>target[a]):
                continue
            yield from walk(p+(a,), t)
    return list(walk((),[0,0,0]))

def generators(k, p):
    """Seminormal Hecke generators, braid eigenvalues v and -1/v."""
    index = {a:i for i,a in enumerate(p)}
    angle = np.pi/(3+k)
    v = np.exp(1j*angle)
    def num(c):
        return np.sin(c*angle)/np.sin(angle)
    I = eye(len(p), dtype=complex, format='csr')
    g = []
    for i in range(len(p[0])-1):
        entries = []
        for j, a in enumerate(p):
            t = a[i+1]
            s = a[i]
            c = a[:i+1].count(t)-t-a[:i].count(s)+s
            entries.append((j,j,v**c/num(c)))
            b = a[:i]+(t,s)+a[i+2:]
            if b in index and b != a:
                entries.append((j,index[b],np.sqrt(1-1/num(c)**2)))
        r,c,z = zip(*entries)
        G = csr_matrix((z,(r,c)),shape=I.shape)
        check((G@G.getH()).toarray(),I.toarray())
        if i:
            H = g[-1]
            check((G@H@G-H@G@H).toarray(),0)
        g.append(G)
    # Antisymmetrize the first two fundamental lines in each triple.
    # Remove the totally antisymmetric summand to obtain the adjoint.
    proj = I
    for i in range(0,len(g),3):
        A,B = g[i:i+2]
        two = (v*I-A)/(v+1/v)
        three = (I-(A+B)/v+(A@B+B@A)/v**2-A@B@A/v**3)/(1+2/v**2+2/v**4+1/v**6)
        proj = proj@(two-three)
    check((proj@proj-proj).toarray(),0)
    check((proj-proj.getH()).toarray(),0)
    return g,proj.toarray()

def basis(P):
    # Orthonormalize nonzero columns in lexicographic path order.
    Q = []
    for w in P.T:
        z = w.copy()
        for f in Q:
            z -= f*np.vdot(f,z)
        if np.linalg.norm(z)>1.e-7:
            Q.append(z/np.linalg.norm(z))
    return Q

def adjoint(k):
    p = paths(k,6)
    _,two = generators(k,p)
    q = paths(k,12,[4,4,4])
    g,four = generators(k,q)
    def rotate(Z):
        for _ in range(3):
            for G in g[::-1]:
                Z = G@Z
        return Z
    shapes = [(2,2,2),(3,2,1),(4,1,1),(3,3,0),(4,2,0)]
    blocks = []
    for a in shapes:
        ids = [i for i,t in enumerate(p) if tuple(t.count(r) for r in range(3))==a]
        for i,u in enumerate(basis(two[:,ids])):
            for j,v in enumerate(basis(two[:,ids])):
                blocks.append((a,i,j,np.outer(u,v.conj())))
    assert len(blocks)==round(four.trace().real)
    d = dim((2,1),3,k)
    s = [i for i,t in enumerate(q) if t[:6].count(0)==2 and t[:6].count(2)==2]
    vacuum, = basis(four[:,s])
    omega = rotate(vacuum)*d
    check(four@omega,omega)
    groups = defaultdict(list)
    for a,t in enumerate(q):
        groups[t[6:]].append((a,p.index(t[:6])))
    def apply_pair(A,x):
        y = np.zeros_like(x)
        for group in groups.values():
            s,t = map(list, zip(*group))
            y[s] = A[np.ix_(t,t)]@x[s]
        return y
    U = np.column_stack([apply_pair(A,omega) for a,i,j,A in blocks])
    D = np.array([dim(a,3,k) for a,i,j,A in blocks])
    check(U.conj().T@U,np.diag(D))
    C = (rotate(U).conj().T@U)/D[:,None]
    C /= C[0,0]*d
    check(C.conj().T@(D[:,None]*C),np.diag(D))
    check(np.linalg.matrix_power(C,4),np.eye(len(D)))
    diag = np.array([i==j for a,i,j,A in blocks])
    check(C[0],D*diag/d)
    check(C[:,0],diag/d)
    print("SU(3) level",k,"adjoint, channel sizes",D.round(5))
    print(C.round(5))
    return C


def vector(N, k, sigma):
    a = np.pi/(k+N-2) if sigma == 1 else np.pi/(2*(k+N+1))
    exponent = N-1 if sigma == 1 else 2*N+1
    def character(x):
        return sigma+np.sin(exponent*x)/np.sin(x)
    d,g = character(a),character(2*a)
    ds,da = (d*d+g-1-sigma)/2,(d*d-g-1+sigma)/2
    D = np.array([1., ds, da])
    C = np.empty((3,3))
    C[:,0] = 1/d
    C[0,:] = D/d
    C[1:,1:] = sigma*(np.eye(2)-D[1:]/(d*(d-sigma)))
    v = np.exp(1j*a)
    braid = np.array([sigma*v**(-exponent),v,-1/v])
    check(C@C,np.eye(3))
    check(C.T@(D[:,None]*C),np.diag(D))
    check(C@braid,sigma/braid)
    return C

def polynomial(N,k,r,column=False):
    m = min(r, N-r if column else k-r)
    def dims(i):
        if column:
            return (dim([2]*(r-i)+[1]*(2*i),N,k),
                    dim([2]*i+[1]*(N-2*i),N,k))
        return (dim((r+i,r-i),N,k),dim([2*i]+[i]*(N-2),N,k))
    d,e = np.array([dims(i) for i in range(m+1)]).T
    a = np.pi/(k+N)
    z = np.sin(np.arange(m+1)*a)*np.sin(np.arange(1,m+2)*a)/np.sin(a)**2
    V = np.vander(z,m+1,increasing=True)
    Q,R = np.linalg.qr(np.sqrt(d[:,None])*V)
    C = np.sign(np.diag(R))[:,None]*Q.T*np.sqrt(d[None,:]/e[:,None])
    check(C.T@(e[:,None]*C),np.diag(d))
    check(C@V,np.triu(C@V))
    if r == 1 and not column:
        s = np.sin
        check(C[:,::-1],np.array([[s((N+1)*a),s((N-1)*a)],[s(a),-s(a)]])/s(2*a))
    return C

def small_checks():
    b = 2/(5+np.sqrt(5))
    check(vector(2,2,-1)[1:,1:],np.array([[b-1,b],[b,b-1]]))
    for k in range(2,10):
        for N in range(5,10):
            vector(N,k,1)
        for N in range(2,8):
            vector(N,k,-1)
        for N in range(2,9):
            for r in range(1,k+1):
                polynomial(N,k,r)
            for r in range(1,N):
                polynomial(N,k,r,True)
        # Lambda^2 of SU(4) is the SO(6) vector. Reorder both pairings.
        C = polynomial(4,k,2,True)
        check(C[[0,2,1],:][:,[2,0,1]],vector(6,k,1))
    print("Vector braid, dimension, polynomial and SU(4)/SO(6) checks passed at k=2..9")

if __name__=="__main__":
    small_checks()
    np.set_printoptions(linewidth=140,suppress=True)
    for k in (2,3,4):
        C = adjoint(k)
        n = {2:2, 3:7, 4:8}[k]
        assert C.shape == (n,n)
        if k == 2:
            d = (1+np.sqrt(5))/2
            check(C,np.array([[1,d*d-1],[1,-1]])/d)
        if k == 3:
            check(C[0],np.array([1,3,0,0,3,1,1])/3)
    print("Adjoint path, vacuum, dimension and rotation checks passed.")

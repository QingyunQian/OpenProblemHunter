"""Integer certificate for a 16-setting W-state Bell inequality.
Run python3 verify.py (NumPy) or python3 verify.py --stdlib (much slower).
"""
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[var] = "1"
from itertools import permutations, product, combinations_with_replacement
from math import isqrt
import sys

N = 17
I = range(N)
H = 10**6
Z = (822292, 484141, 230453)
OFF = (0,1,0)
COEFF = (
    -11174938, -5607915, -2599009, -1252035, -4368582, -156154, -866624,
    -418059, -296079, -790077, -725041, 440262, -990097, -53183, 438140,
    292063, -729723, -81621, 531102, -658592, 634764, -1153889, 260448,
    -212065, 910345, -568474, -9493969, 445277, 760325, -47746, -427323,
    -33262, -1099937, 29803, -854417, -441098, 236431, -137383, -191427,
    557656, 700038, -871624, 560713, -735271, -361812, -292678, -18398,
    -540275, -789298, 560510, -120429, 571520, -638802, -364974, 0, -197597,
    -1015958, -1694154, 546899, -351305, -208463, -348084, 105583, 46310,
    -98514, 384774, -11999, 34978, 152240, 170926, -10281, 246473, -62005,
    126762, -415987, 925743, 366103, 629323, -441207, -230509, -397781,
    379527, -478655, -117783, 291510, -310847, -248059, -181078, 37668,
    175734, 175395, -93559, -94030, 499176, 947667, -94525, 302785, 106928,
    -51798, -985947, 224581, -546637, -402668, -375438, 204585, 555606,
    -60007, -193641, 20434, 146465, 8083, 299450, -153124, -161230, 158388,
    -151314, -133761, -333091, 304319, 104753, 11459, 226889, -5166, 53500,
    -75508, 209822, -225118, 143381, 60624, 15683
)
LOCAL = 200000083
CUT = 54772606   # denominator 10**8

def dihedral():
    for s,v in product(range(5),(1,-1)):
        yield (0,1) + tuple(2+5*t+(s+v*j-int(v<0)*h)%5
                            for t,h in enumerate(OFF) for j in range(5))

G = tuple(dihedral())

def tensor():
    T = {}
    ids = []
    for x in combinations_with_replacement(I,3):
        if x == (0,0,0) or x in T:
            continue
        c = COEFF[len(ids)]
        ids.append(x)
        for g in G:
            for y in permutations(g[i] for i in x):
                if y in T and T[y] != c:
                    raise ArithmeticError("Inconsistent orbit")
                T[y] = c
    assert len(ids) == len(COEFF) == 130
    T[0,0,0] = 0
    assert len(T) == N**3
    assert all(T[x] == T[g[x[0]],g[x[1]],g[x[2]]] for g in G for x in T)
    return T

def quantum(T):
    # Dot products in the transverse plane have denominator 4*R**2*H**2.
    R = 10**18
    D = 4*R*R
    p = isqrt(5*R*R)
    angles = [(4*R,4*R),(R+p,R+p+1),(p-R,p-R+1),
              (R-p-1,R-p),(-R-p-1,-R-p),(-4*R,-4*R)]
    z = [0,H]+[v for v in Z for j in range(5)]
    phi = [0,0]+[2*j+h for h in OFF for j in range(5)]
    def tr(i,j):
        u = (H*H-z[i]**2)*(H*H-z[j]**2)*R*R
        t = isqrt(u)
        h = (phi[i]-phi[j])%10
        c = angles[min(h,10-h)]
        b = [v*w for v in c for w in (t,t+int(t*t<u))]
        return (min(b),max(b))
    dots = {(i,j):tr(i,j) for i,j in product(I,repeat=2)}
    def term(i,j,k,s):
        if i==0:
            if j==0:
                return z[k]*D*H**2
            return (2*dots[j,k][s]-D*z[j]*z[k])*H
        return (-3*D*z[i]*z[j]*z[k]+2*(z[i]*dots[j,k][s]+z[j]*dots[k,i][s]+z[k]*dots[i,j][s]))
    assert all(0 <= t <= H for t in z)
    q = [sum(c*term(*sorted(x),r ^ int(c<0)) for x,c in T.items()) for r in (0,1)]
    den = 3*D*H**3
    assert 0 < q[0] <= q[1]
    print("quantum enclosure numerators", *q, "denominator", den)
    print("floor of 10^8 L / Q_lower", LOCAL*den*10**8//q[0])
    assert LOCAL*den*10**8 < CUT*q[0]

def signs(n):
    return [1]+[1-2*((n>>i)&1) for i in range(16)]

def representatives():
    for n in range(65536):
        a = signs(n)
        if all(n >= sum(1<<(i-1) for i in range(1,17) if a[g[i]]<0) for g in G):
            yield a

def plain(T,A):
    # Flip just one coordinate of B per step along the reflected Gray code.
    moves = [(m & -m).bit_length() for m in range(1,65536)]
    top = -sum(abs(c) for c in T.values())
    for a in A:
        M = [[sum(a[i]*T[i,j,k] for i in I) for k in I] for j in I]
        v = list(map(sum,zip(*M)))
        top = max(top,v[0]+sum(map(abs,v[1:])))
        delta = [[2*x for x in row] for row in M]
        neg = [[-x for x in row] for row in delta]
        direction = [0]*17
        for j in moves:
            u = neg[j] if direction[j]==0 else delta[j]
            direction[j] ^= 1
            v = [x+y for x,y in zip(v,u)]
            top = max(top,v[0]+sum(map(abs,v[1:])))
    return top

def vectorized(T,A):
    import numpy as np
    norm = sum(abs(x) for x in T.values())
    if norm >= 2**31:
        raise ArithmeticError("coefficient norm exceeds int32 certificate")
    t = np.array([T[x] for x in product(I,repeat=3)],dtype=np.int32).reshape(N,-1)
    M = (np.array(A,dtype=np.int32) @ t).reshape(-1,N,N)
    B = np.array([signs(i)[:9] for i in range(256)],dtype=np.int32)
    C = B[:,1:]
    best = -norm
    for u in range(0,len(M),4):
        P = M[u:u+4]
        L = (B @ P[:,:9]).transpose(0,2,1).copy()
        R = (C @ P[:,9:]).transpose(0,2,1).copy()
        S = L[:,0,:,None]+R[:,0,None,:]
        tmp = np.empty_like(S)
        for k in range(1,N):
            np.add(L[:,k,:,None],R[:,k,None,:],out=tmp)
            np.abs(tmp,out=tmp)
            S += tmp
        best = max(best,int(S.max()))
    return best

def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    T = tensor()
    print("coefficient norm",sum(abs(c) for c in T.values()))
    quantum(T)
    a, b = signs(0), signs(63488)
    d = [sum(T[i,j,k]*a[i]*b[j] for i,j in product(I, repeat=2)) for k in I]
    assert d[0]+sum(map(abs,d[1:])) == LOCAL
    A = list(representatives())
    print("first-party representatives",len(A),"pairs",len(A)*65536,flush=True)
    assert len(A)==7072
    if "--stdlib" in sys.argv:
        bound = plain(T,A)
    else:
        for i in (0,1,217,3003,7071):
            assert vectorized(T,[A[i]]) == plain(T,[A[i]])
        bound = vectorized(T,A)
    print("local maximum",bound)
    assert bound==LOCAL
    print("Strict upper bound",CUT,"/ 100000000")

if __name__ == "__main__":
    verify()

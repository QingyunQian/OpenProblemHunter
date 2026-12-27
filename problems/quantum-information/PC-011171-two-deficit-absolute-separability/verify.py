"""Exact Gaussian-integer filter identities at the unequal-deficit endpoint."""
from collections import defaultdict


def scalar(s, A):
    return {(i,j):(s*x,s*y) for (i,j),(x,y) in A.items()}


def imaginary(A):
    return {ij:(-y,x) for ij,(x,y) in A.items()}


def add(*As):
    C = defaultdict(lambda: (0,0))
    for A in As:
        for ij,(x,y) in A.items():
            a,b = C[ij]
            C[ij] = a+x,b+y
    return {ij:v for ij,v in C.items() if v != (0,0)}


def adj(A):
    return {(j,i):(x,-y) for (i,j),(x,y) in A.items()}


def mul(A,B,*rest):
    C = defaultdict(lambda: (0,0))
    for (i,j),(a,b) in A.items():
        for (k,l),(x,y) in B.items():
            if j == k:
                p,q = C[i,l]
                C[i,l] = p+a*x-b*y,q+a*y+b*x
    result = add(C)
    return mul(result, *rest) if rest else result


def check(m,n):
    I = {(i,i):(1,0) for i in range(m*n)}
    # E = 5 |e0><y|, y = (3,4,0,...)/5, determinant parameter 16.
    E = {(k,j*n+k):(v,0) for k in range(n) for j,v in enumerate((3,4))}
    H = add(E,adj(E))
    K = imaginary(add(E,scalar(-1,adj(E))))
    # Two equal-norm, orthogonal columns with V* E V = 0.
    V = {}
    for i in range(2):
        for row, val in ((i,4),(n+i,-3),(n+2+i,5),
                         (2*n+i,2),(2*n+2+i,1)):
            V[row,i] = val,0
    norm = 55
    eye2 = {(i,i):(norm,0) for i in range(2)}
    assert mul(adj(V),V) == eye2 and not mul(adj(V),E,V)
    D = {(0,0):(15,0),(1,1):(8,0)}
    # R is the deficit multiplied by T. The spectrum of R/T is 15/16, 1/2, 0...
    T = norm*16
    R = mul(V,D,adj(V))
    terms = []
    for h,s,p in ((H,4,2),(H,-1,8),(K,2,5),(K,-2,5)):
        # B = 8 F, probability p/20.
        B = add(scalar(8,I),scalar(s,h))
        assert mul(adj(V),B,V) == scalar(8,eye2)
        # Each filtered local block is rank one on span{e0,e1}.
        for k in range(n):
            x,y = B.get((k,n+k),(0,0))
            a = B[k,k][0]
            b = B[n+k,n+k][0]
            assert a > 0 and b > 0 and a*b == x*x+y*y
        terms.append(scalar(p,add(scalar(8*T,B),scalar(-1,mul(B,R,B)))))
    correction = add(mul(E,R,adj(E)),mul(adj(E),R,E))
    assert add(*terms,scalar(80,correction)) == scalar(1280,add(scalar(T,I),scalar(-1,R)))


for dims in ((3,4),(4,5),(7,6)):
    check(*dims)
# Principal minor determinant times 4*16^2 at and beyond the endpoint.
assert 4*(16-15)*16 - 8**2 == 0
assert 4*(16-15)*16 - 9**2 < 0
print("PASS 12 filter isometries, 3 exact recombinations, endpoint and NPT minors")

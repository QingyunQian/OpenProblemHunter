"""Finite algebra checks for the vacuum correction, factorization and reflection."""
from fractions import Fraction as F
from itertools import product

L = 4
N = 1 << L
indices = range(N)
pairs = list(product(indices, repeat=2))
def op(fn):
    return {(i,j):F(fn(i,j)) for i,j in pairs}
def add(a,b,c=1):
    return {ij:a[ij]+c*b[ij] for ij in pairs}
def compress(a,m):
    return op(lambda i,j: a[i&m,j&m] if (i^j)&~m == 0 else 0)

D = op(lambda i,j: F((7*i+3*j+5*i*j)%19-9,13))
zero = op(lambda i,j:0)
Y, prev = zero, zero
masks = [2,7,15]
for mask in masks:
    c = compress(D,mask)
    s = add(c,prev,-1)
    y = op(lambda i,j: s[i&mask,0] if not (j&mask or (i^j)&~mask) else 0)
    assert all(y[i,0]==s[i,0] for i in indices)
    Y = add(Y,y)
    prev = c
assert all(D[i,0] == Y[i,0] for i in indices)
A = add(D,Y,-1)
prev = zero
recovered = zero
for mask in masks:
    c = compress(A,mask)
    s = add(c,prev,-1)
    assert all(s[i,0]==0 for i in indices)
    for k in range(L):
        p = 1 << k
        if p & mask:
            # Diagonal right multipliers, first defective site in the ball
            z = op(lambda i,j: s[i,j] if j&p and not (j&mask&(p-1)) else 0)
            recovered = add(recovered,z)
    prev = c
assert recovered == A
print("3 shell increments, correction on vacuum and full 16x16 factorization PASS")

def reflect(i):
    return int(format(i,'04b')[::-1],2)

# Local basis on middle pair in order |00>,|01>,|10>,|11>.
# Real orthogonal gate maps 00 to the singlet and 11 to the triplet.
# Use unnormalized vectors, carrying their norm squared explicitly.
basis = [(0,1,-1,0),(1,0,0,0),(0,0,0,1),(0,1,1,0)]
vectors = [[basis[(i>>1)&3][(j>>1)&3] if (i^j)&9 == 0 else 0
            for j in indices] for i in indices]
assert all(sum(a*b for a,b in zip(vectors[i],vectors[j])) == 0
           for i,j in pairs if i!=j)
assert all(any(v) for v in vectors)
assert all(vectors[0][reflect(i)] == -vectors[0][i] for i in indices)
def weight(i):
    return bin(i).count("1")
def matrix(i,j):
    return sum(F(weight(k)*v[i]*v[j],sum(a*a for a in v))
               for k,v in enumerate(vectors))
K = op(matrix)
assert all(K[i,j]==K[reflect(i),reflect(j)] for i,j in pairs)
assert all(sum(K[i,j]*v[j] for j in indices)==weight(k)*v[i]
           for i in indices for k,v in enumerate(vectors))
assert min(weight(k) for k in range(1,N))==1
print("4 sites, reflection character -1, unique ground state, exact gap 1 PASS")

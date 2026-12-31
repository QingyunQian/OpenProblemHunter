"""Binary endpoint checks and exact unnormalized Clifford teleportation."""
from itertools import product
from fractions import Fraction as F
from math import factorial

assert 24 + F(4**8-24,2**19) < F(97,4)
assert factorial(4)==24
print("Haar expected potential",24 + F(4**8-24,2**19),"< 24.25")

def parity(n):
    return bin(n).count("1")%2

for m in range(2,9):
    B = [v for v in range(1<<m) if not parity(v)]
    R = [v for v in B if all(not parity(v&w) for w in B)]
    assert R == ([0] if m%2 else [0,(1<<m)-1])
print("Endpoint radicals, lengths 2 through 8 PASS")

labels = list(product(range(4),repeat=2))
def lift(label):
    return sum([0,3,6,5][q]<<(4*k) for k,q in enumerate(label))
def comm(a,b):
    return sum((x&1)*(y>>1)+(x>>1)*(y&1) for x,y in zip(a,b))%2
for a,b in product(labels,repeat=2):
    assert parity(lift(a)&lift(b)) == comm(a,b)
    assert all(not parity(lift(a)&mask) for mask in (15,240))
print("256 commutator checks and block preservation PASS")

# Exact Gaussian integers. Drop common norm factors in unitaries and Bell bras.
def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def kron(A,B):
    return [[x*y for x in a for y in b] for a in A for b in B]
def adj(A):
    return [[x.conjugate() for x in col] for col in zip(*A)]
I=[[1,0],[0,1]]
X=[[0,1],[1,0]]
Z=[[1,0],[0,-1]]
H=[[1,1],[1,-1]]
S=[[1,0],[0,1j]]
CX=[[int(i==(j^((j&1)<<1))) for j in range(4)] for i in range(4)]
P=[I,X,Z,mul(X,Z)]
Paulis=[kron(P[a],P[b]) for a,b in labels]
def scale(c,M):
    return [[c*x for x in row] for row in M]
count=0
for U in [kron(H,I),kron(S,I),CX]:
    r = mul(U,adj(U))[0][0]
    for p in Paulis:
        # Choi contraction with a real Pauli Bell bra gives U p
        branch=mul(U,p)
        correction=mul(U,mul(adj(p),adj(U)))
        assert any(correction==scale(r*phase,q)
                   for q in Paulis for phase in (1,-1,1j,-1j))
        assert mul(correction,branch)==scale(r,U)
        count+=1
print(count,"corrected Bell branches for H, S and CNOT PASS")

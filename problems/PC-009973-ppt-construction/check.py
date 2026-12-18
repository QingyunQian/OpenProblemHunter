"""Rational reproduction of the two-qutrit branch. Run with asserts enabled."""
from fractions import Fraction as F
from itertools import combinations, permutations, product

n = 9
R = range(n)
I = [[F(i == j) for j in R] for i in R]


def outer(v):
    den = sum(a*a for a in v)
    return [[F(a*b, den) for b in v] for a in v]


def transpose(A):
    return list(zip(*A))


def mult(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in transpose(B)] for row in A]


def pt(A):
    return [[A[i-i%3+j%3][j-j%3+i%3] for j in R] for i in R]


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for i in range(len(v)):
            a = v[i]
            if not a:
                continue
            if i in basis:
                v = [u-a*b for u,b in zip(v,basis[i])]
            else:
                basis[i] = [u/a for u in v]
                break
    return len(basis)


def determinant3(A):
    return sum((1 if (j-i)%3==1 else -1)*A[0][i]*A[1][j]*A[2][k]
               for i,j,k in permutations(range(3)))


def flatten(A):
    return [x for row in A for x in row]


a = [(1,0,0),(1,-1,0),(0,0,1),(0,1,-1),(1,1,1)]
b = [a[j] for j in (1,2,3,0,4)]
for family in (a,b):
    dets = []
    for triple in combinations(family,3):
        denom = 1
        for v in triple:
            denom *= sum(x*x for x in v)
        dets.append(F(determinant3(triple)**2,denom))
    assert min(dets) >= F(1,27)
    print("minimum squared normalized 3-column determinant",min(dets))
tiles = [[x*y for x in u for y in v] for u,v in zip(a,b)]
for u,v in combinations(tiles,2):
    assert sum(x*y for x,y in zip(u,v)) == 0
atoms = [outer(t) for t in tiles]
P = [[sum(B[i][j] for B in atoms) for j in R] for i in R]
S = [[I[i][j]-P[i][j] for j in R] for i in R]
assert mult(S,S)==S and pt(S)==S and rank(S)==4
# Complexify the real space of Hermitians. The action on all complex
# matrices is complex-linear and the matrix units are a basis there.
equations = []
for i,j in product(R,repeat=2):
    E = [[F(k==i and l==j) for l in R] for k in R]
    v = flatten(mult(mult(S,E),S))
    w = flatten(mult(mult(S,pt(E)),S))
    eq = [x-y for x,y in zip(flatten(E),v)] + [x-y for x,y in zip(flatten(pt(E)),w)]
    equations.append(eq)
assert rank(equations)==80
assert rank([row+[F(i//9==i%9)] for i,row in enumerate(equations)])==81
print("support constraints rank 80, with trace 81")
K = 729**2
for k in range(6):
    # One half of the anchor plus one half of the mean of k crossings.
    lam = F(1,2*K) if k else F(0)
    rho = [[(1-lam)*S[i][j]/4 +
            (lam*sum(B[i][j] for B in atoms[:k])/k if k else 0)
            for j in R] for i in R]
    assert sum(rho[i][i] for i in R)==1 and pt(rho)==rho
    assert rank(rho)==4+k
    score = K*sum(P[i][j]*rho[j][i] for i,j in product(R,repeat=2))
    assert score==K*lam<1
    print("rank pair",rank(rho),rank(pt(rho)),"score",score)
print("All checks passed.")

# Different rank certificate. Work mod 101 with integer kernel vectors,
# directly testing annihilation from both sides before/after transposition.
def mod_rank(mat, p=101):
    a = [[int(x) % p for x in row] for row in mat]
    t = 0
    for j in range(len(a[0])):
        u = next((u for u in range(t,len(a)) if a[u][j]),None)
        if u is None:
            continue
        a[t],a[u] = a[u],a[t]
        inv = pow(a[t][j], -1, p)
        for i in range(t+1,len(a)):
            q = a[i][j]*inv % p
            if q:
                a[i] = [(x-q*y)%p for x,y in zip(a[i],a[t])]
        t += 1
    return t


def gamma_index(i,j):
    return 9*(3*(i//3)+j%3)+3*(j//3)+i%3


rows = []
for tile,i,swap,gamma in product(tiles,R,(0,1),(0,1)):
    row = [0]*81
    for j,x in enumerate(tile):
        a0,b0 = (j,i) if swap else (i,j)
        row[gamma_index(a0,b0) if gamma else 9*a0+b0] = x
    rows.append(row)
assert mod_rank(rows)==80
assert mod_rank(rows+[flatten(I)])==81
print("Independent left/right kernel constraints mod 101 give 80 and 81.")
# Each extra positive-weight tile is an independent direction orthogonal
# to the complement. Multiplying S by 18 clears its denominators.
assert all((18*x).denominator==1 for x in flatten(S))
for k in range(6):
    assert mod_rank([[18*x for x in row] for row in S]+tiles[:k])==4+k
print("Independent support ranks mod 101 passed for 4 through 9.")

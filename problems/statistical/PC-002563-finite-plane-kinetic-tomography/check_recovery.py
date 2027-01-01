"""Exact 2D check with noncommuting stationary covariances, noise and drag."""
from fractions import Fraction as Q


def mat(a, b, c, d):
    return ((Q(a), Q(b)), (Q(c), Q(d)))


def tr(a):
    return tuple(zip(*a))


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(r, c)) for c in tr(b)) for r in a)


def add(*args):
    return tuple(tuple(sum(col) for col in zip(*rows)) for rows in zip(*args))


def scale(x, a):
    return tuple(tuple(t*x for t in row) for row in a)


def det(a):
    return a[0][0]*a[1][1]-a[1][0]*a[0][1]


def inv(a):
    (x, y), (u, v) = a
    return scale(1/det(a), mat(v, -y, -u, x))


def trace(a):
    return a[0][0]+a[1][1]


def from_projections(a):
    def project(n):
        return sum(n[i]*a[i][j]*n[j] for i in range(2) for j in range(2))
    x, y = project((1, 0)), project((0, 1))
    z = (project((1, 1))-x-y)/2
    return mat(x, z, z, y)


# Construct the diffusion from the *original*, unsimplified covariance equations.
C = mat(3, 1, 1, 2)
B = mat(0, 1, -1, 0)
A = mat(4, 1, 1, 3)
G = mat(3, -1, -1, 2)
K = mul(add(A, scale(-1, mul(G, B))), inv(C))
H = add(mul(K, tr(B)), mul(G, A))
D = scale(Q(1, 2), add(H, tr(H)))
M = mul(B, inv(C))
S = add(A, scale(-1, mul(M, tr(B))))
for t in (S, C, G, A, D):
    assert t == tr(t) == from_projections(t)
    assert det(t) > 0 and t[0][0] > 0
assert mul(G, D) != mul(D, G) and K != tr(K)
# Invert GS+SG=R by scalar elimination.
R = add(scale(2, D), scale(-1, mul(M, S)), scale(-1, mul(S, tr(M))))
(a, b), (_, c) = S
(r, t), (_, u) = R
v = (t-b*(r/a+u/c)/2)/(a+c-b*b*(1/a+1/c))
g = mat((r/2-b*v)/a, v, v, (u/2-b*v)/c)
assert g == G and mul(add(A, scale(-1, mul(g, B))), inv(C)) == K
# V = MY + epsilon with independent epsilon of covariance S.
P = mul(D, inv(S))
U = add(G, scale(-1, P))
V = mul(add(G, scale(-2, P)), M)
err = add(mul(mul(U, S), tr(U)), mul(mul(V, C), tr(V)))
rate = trace(mul(inv(D), err))
assert rate > 0
for name, t in (("stiffness", K), ("diffusion", D), ("recovered drag", g)):
    print(name, [[str(x) for x in row] for row in t])
print("reversal entropy rate", rate)
print("exact recovery passed")

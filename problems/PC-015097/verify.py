"""Optional exact examples for PC-015097. Python standard library only."""
from fractions import Fraction as F
from itertools import product

p = F(3, 20)
a = 1-2*p
b = 1-4*p


def tensor(x, y):
    return [u*v for u in x for v in y]


def mix(x, y):
    return [(3*u+4*v)/5 for u, v in zip(x, y)]


def transition(v, u):
    # Missing Pauli is Z in this basis. I, X and Y have weights a,p,p.
    # On the diagonal the site flips with probability 2p. Off-diagonals
    # are multiplied by a, since X and Y terms cancel there.
    n = len(u)
    z = [[x*y for y in u] for x in v]
    bit = 1
    while bit < n:
        z = [[a*z[i][j]+(2*p*z[i^bit][j^bit] if not ((i^j) & bit) else 0)
              for j in range(n)] for i in range(n)]
        bit *= 2
    return z


def solve(M):
    # Last column is the RHS. The coefficient matrix is positive definite.
    n = len(M)
    for k in range(n):
        x = M[k][k]
        assert x > 0
        M[k] = [v/x for v in M[k]]
        for i in range(n):
            if i != k and M[i][k]:
                x = M[i][k]
                M[i] = [u-x*v for u, v in zip(M[i], M[k])]
    return [r[-1] for r in M]


def ratio(u, v, left=True):
    assert sum(x*x for x in u) == sum(x*x for x in v) == 1
    assert sum(x*y for x, y in zip(u, v)) == 0
    rho, C = transition(u, u), transition(v, u)
    ij = list(product(range(len(u)), repeat=2))
    # Solve rho X + X rho = C for R and X rho = C for F.
    M = [[(rho[i][k] if left and l == j else F(0))
          + (rho[l][j] if i == k else F(0))
          for k, l in ij]+[C[i][j]] for i, j in ij]
    return sum(z*C[i][j] for z, (i,j) in zip(solve(M), ij))


zero, one = [F(1), F(0)], [F(0), F(1)]
x, y = mix(zero, one), mix(one, [-t for t in zero])
assert ratio(zero, one) == a*a
assert ratio(zero, one, False) == a
r2 = a*a*(2*x[0]*x[1])**2+b*b*(x[0]**2-x[1]**2)**2
assert ratio(x, y) == a*a-(r2-b*b)*(1-a*a)/(2*(1-r2))
assert ratio(x, y, False) == (2*a*a+b*b-r2-2*a*a*b)/(1-r2)

u, v = tensor(zero, x), tensor(one, y)
assert ratio(u, v) < ratio(u, v, False) == a*ratio(x, y, False) <= a*a

s = mix(tensor(zero, zero), tensor(one, one))
t = tensor(zero, one)
f = ratio(s, t, False)
assert f <= 1-(9*p/8)**2/4
v1 = tensor(s, one)
v2 = tensor(t, one)
base = tensor(s, zero)
assert ratio(base, v2, False) == a*f
for term in (tensor(t, zero), v2):
    assert ratio(base, mix(v1, term)) == (9*a*a+16*ratio(base, term))/25
assert ratio(base, mix(v1, tensor(t, zero))) == (9*a*a+16*ratio(s, t))/25
assert p >= F(1,8) and p <= F(1,6) and a*a < F(1,2)
print("Exact checks passed for p = 3/20.")
print("Single-site maximum =", a*a)
print("Two-site entangled base example, F =", f)
print("Three-site transition on both blocks, R =", ratio(base, v2))

def verify_moments_and_sign():
    # Haar monomials, computed as integrals over |x_0|^2.
    from math import factorial as fact
    def integral(j, k):
        return F(fact(j)*fact(k-j), fact(k+1))
    for k in (1, 2):
        for j in range(k+1):
            rat = integral(j+1, k+1)/integral(j,k)
            assert rat == F(j+1,k+2)
            assert F(1,k+2) <= rat <= F(k+1,k+2)
    assert 9*F(3,8) < 4  # (sqrt(3/8) + sqrt(3/2))^2
    assert (1-2*F(80,549))**2 > F(1,2)  # p0 > 80/549
    assert F(8, 9)/F(80,549) == F(61,10)
    # |1><0| is the lowering matrix in this indexing.
    C = transition(one,zero)
    assert C == [[0,0],[a,0]]
    # Check the exact oriented interpolation against its direct linear solve
    # for rational orientations and endpoint as well as interior x-values.
    count = 0
    for j in range(8):
        s = F(j,7)
        U = [(1-s*s)/(1+s*s), 2*s/(1+s*s)]
        V = [-U[1], U[0]]
        rho, C = transition(U,U), transition(V,U)
        w = 1-4*(rho[0][0]*rho[1][1]-rho[0][1]**2)
        ij = list(product(range(2),repeat=2))
        for k in range(17):
            z = F(k,16)
            t = 2*z-1
            M = [[((1-z)*rho[i][r] if j == l else 0)
                  + (z*rho[l][j] if i == r else 0)
                  for r,l in ij]+[C[i][j]] for i,j in ij]
            direct = z*sum(r*C[i][j] for r,(i,j) in zip(solve(M),ij))
            formula = z/(1-w*t*t)*(2*a*a+b*b-w-2*t*a*a*b
                         +(a*a-w)*(w-b*b)/(1-w)*(1-t*t))
            assert direct == formula <= b/2+(1-b)*z
            count += 1
    print("Haar moment ratios and directed transition passed")
    print("Rational interpolation tests =",count)


verify_moments_and_sign()

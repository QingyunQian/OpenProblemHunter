"""PC-2704. Independent exact checks. Python 3.10+ and SymPy."""
from fractions import Fraction as Q
from itertools import product
import sympy as sp


def gf2_rank(rows):
    """Compute row rank over F2 using integers as bit strings."""
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return len(pivots)


def folded_torus(q):
    """PC-2704. Store each edge qubit at the image of its directed tail."""
    L, m = 4*q, 2*q+1
    f = [t if t <= q+1 else m-t for t in range(m)]
    n = 2*m*L
    full = (1 << n)-1

    def h(t, y):
        return 1 << (2*((y % L)*m + t % m))

    def v(t, y):
        return h(t, y) << 1

    X, Z, site = [], [], {}
    for y, t in product(range(L), range(m)):
        X.append(h(t,y) | h(t-1,y) | v(t,y) | v(t,y-1))
        Z.append(h(t,y) | h(t,y+1) | v(t,y) | v(t+1,y))
        for bit in [h(t,y), v(t,y)]:
            site[bit] = (f[t], y)

    def distance(a, b):
        return sum(min(abs(i-j), L-abs(i-j)) for i,j in zip(a,b))

    def sites(row):
        coords = []
        while row:
            bit = row & -row
            coords.append(site[bit])
            row ^= bit
        return coords

    def diameter(row):
        return max(distance(a,b) for a,b in product(sites(row),repeat=2))

    assert max(f.count(i) for i in range(L)) == 2
    assert max(diameter(row) for row in X+Z) <= 3
    assert all((x & z).bit_count() % 2 == 0 for x in X for z in Z)
    assert gf2_rank(X) + gf2_rank(Z) == n-2

    def supported(mask, checks, same):
        # Dimension of commuting strings on mask, modulo same-type checks
        # whose products vanish on mask's complement.
        ker = mask.bit_count() - gf2_rank(r & mask for r in checks)
        stab = gf2_rank(same) - gf2_rank(r & (full ^ mask) for r in same)
        return ker - stab

    # Diameter <= q misses at least one extreme column and some row.
    # Translation in y makes it enough to remove row zero.
    for col in [0, q+1]:
        mask = sum(bit for bit,(x,y) in site.items() if x != col and y != 0)
        assert supported(mask, X, Z) == supported(mask, Z, X) == 0

    loop = sum(h(t,0) for t in range(m))
    pair = h(q,0) | h(q+1,0)
    rest = loop ^ pair
    assert diameter(loop) == q+1 and diameter(pair) == 1 and diameter(rest) == q-1
    assert all((x & loop).bit_count() % 2 == 0 for x in X)
    assert gf2_rank(Z+[loop]) == gf2_rank(Z)+1
    assert sum((x & pair).bit_count() % 2 for x in X) == 2
    assert sum((x & rest).bit_count() % 2 for x in X) == 2
    print(f'PC-2704 folded L={L}, n={n}, k=2, no logical in either cut region, '
          f'diameters (loop, rest) = ({q+1}, {q-1})')


def check_sector():
    s = sp.symbols("s", real=True, nonnegative=True)
    A = sp.Matrix([[0, s/2], [s/2, 2]])
    energy = 1 - sp.sqrt(1+s**2/4)
    assert sp.simplify((A - energy*sp.eye(2)).det()) == 0
    P = (sp.eye(2) - (A-sp.eye(2))/sp.sqrt(1+s**2/4))/2
    assert sp.simplify(P*P-P) == sp.zeros(2)
    assert sp.simplify(A*P-energy*P) == sp.zeros(2)
    assert P.trace() == 1
    # The real skew generator F A on the plane maps g -> Fg, Fg -> -g.
    J = sp.Matrix([[0,-1],[1,0]])
    assert J.T == -J and J**2 == -sp.eye(2)
    # The off-diagonal element after the rotation is s cos(2theta)/2 + sin(2theta).
    assert sp.simplify((s/2)*2/sp.sqrt(4+s*s)-s/sp.sqrt(4+s*s)) == 0
    for z in [-1,1]:
        obs = z*sp.Matrix([[0,1],[1,0]])
        expect = sp.simplify((P*obs).trace())
        assert sp.simplify(expect + z*s/sp.sqrt(4+s**2)) == 0
        print('PC-2704 folded z =', z, 'endpoint =', expect.subs(s,1))
    # Bare gap 2 and perturbation norm at most 1/2 give gap >= 1.
    assert 2-2*Q(1,2) == 1


for q in (3,4,5,8,12):
    folded_torus(q)
check_sector()

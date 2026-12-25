def check(value):
    if not value: raise ArithmeticError("test failed")

# PC-14336. Exact Gaussian integer tests using a realification for ranks.
# Matrices are unnormalized. Positive scaling preserves every tested rank.
from fractions import Fraction

O, I, J = (0, 0), (1, 0), (0, 1)


def bar(z):
    return z[0], -z[1]


def mul(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def power(z, n):
    p = I
    for _ in range(n):
        p = mul(p, z)
    return p


def realrank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Fraction, row))
        for j in sorted(pivots):
            if v[j]:
                v = [a-v[j]*b for a,b in zip(v, pivots[j])]
        for j,q in enumerate(v):
            if q:
                pivots[j] = [t/q for t in v]
                break
    return len(pivots)


def rank(rows):
    real = []
    for row in rows:
        a, b = map(list, zip(*row))
        real += [a+[-v for v in b], b+a]
    n = realrank(real)
    check(n % 2 == 0)
    return n//2


def mon(a, b):
    return [(i,j) for i in range(a+1) for j in range(b+1)]


def ev(z, i, j):
    return mul(power(z,i), power(bar(z),j))


def moments(points, pentagon=False):
    # A regular pentagon with any common rotation has power sums zero
    # for frequencies 1,...,4 and five for frequency zero.
    out = {}
    for i,j in mon(4,4):
        terms = [ev(z,i,j) for z in points]
        out[i,j] = (sum(a for a,b in terms) + 5*(pentagon and i==j),
                    sum(b for a,b in terms))
    return out


def matrix(m, a, b):
    return [[m[i+l,j+k] for k,l in mon(a,b)] for i,j in mon(a,b)]


def check_physical(m):
    # Explicit partial transpose in the original 16-dimensional product basis.
    rho = [[m[i.bit_count(),j.bit_count()] for j in range(16)] for i in range(16)]
    ranks = []
    for b in range(3):
        mask = (1<<b)-1
        pt = [[rho[(i & ~mask)|(j & mask)][(j & ~mask)|(i & mask)]
               for j in range(16)] for i in range(16)]
        reduced = matrix(m, 4-b, b)
        pos = {pair:i for i,pair in enumerate(mon(4-b,b))}
        ids = [pos[( (i & ~mask).bit_count(), (i & mask).bit_count())]
               for i in range(16)]
        check(all(pt[i][j]==reduced[ids[i]][ids[j]] for i,j in mon(15,15)))
        ranks.append(rank(pt))
        check(ranks[-1]==rank(reduced))
    return tuple(ranks)


def check_kernel(m, pair):
    # Test L(p R_22)=L(q R_22)=0 and rank of the ideal in bidegree (4,4).
    rows = []
    for p in pair:
        for i,j in mon(2,2):
            row = [p.get((a-i,b-j),0) for a,b in mon(4,4)]
            for part in range(2):
                check(sum(c*z[part] for c,z in zip(row, m.values()))==0)
            rows.append(row)
    return realrank(rows)


unit = [I, J, (-1,0), (0,-1)]
points = unit + [(2*a,2*b) for a,b in unit]
proper = [{(2,2):1, (1,1):-5, (0,0):4}, {(2,0):1, (0,2):-1}]
common = [{(2,1):1, (1,2):-1, (1,0):-1, (0,1):1},
          {(2,2):1, (2,1):-1, (1,2):-1, (1,1):-1, (1,0):1, (0,1):1}]
double = [{(2,2):1, (1,1):-1}, proper[1]]
for label,m,pair,profile,dim in (
    ("proper-7", moments(points[:-1]), proper, (5,7,7), 17),
    ("proper-8", moments(points), proper, (5,8,7), 17),
    ("circle", moments([O,(2,0)], True), common, (5,7,7), 14),
    ("nonreduced", moments([O]+unit), double, (5,5,5), 17)):
    found = check_physical(m)
    actual = check_kernel(m, pair)
    check(found == profile and actual == dim)
    print(label, "ranks", found, "ideal dimension", actual)

# At the origin xy=0, x^2=y^2 locally. Four coefficient functionals
# plus four ordinary point evaluations test interpolation with multiplicity.
for a,b in [(3,1), (1,3), (4,4)]:
    rows = [[ev(z,i,j) for i,j in mon(a,b)] for z in unit]
    for support in [{(0,0)}, {(1,0)}, {(0,1)}, {(2,0),(0,2)}]:
        rows.append([I if s in support else O for s in mon(a,b)])
    check(rank(rows)==8)
    print("Nonreduced interpolation", (a,b), "rank 8")

# R_22 can miss an evaluation that R_31 recovers exactly.
for mdeg in ((2,2),(3,1),(1,3)):
    rows=[[ev(z,i,j) for i,j in mon(*mdeg)] for z in points]
    v=rank(rows)
    print("all eight",mdeg,"rank",v)
    check(v==(7 if mdeg==(2,2) else 8))
    for j in range(8):
        check(rank(rows[:j]+rows[j+1:])==7)
print("all eight single deletions checked")
# Exactly the same five roots after reduction do not record fourfold contact.
print("reduced points",len(unit)+1,"intersection length",len(unit)+4)

"""Finite prime-field tests for the projective bound. Python 3.10+."""
from itertools import combinations, combinations_with_replacement, product
from math import prod
from check import rank  # also replays the original equality controls

if not __debug__:
    raise SystemExit("Please enable assertions")


def rows_at(rows, positions):
    return [[u[j] for j in positions] for u in rows]


def form_matrix(cols, weights, t, q):
    # Use a possibly redundant row system. Its contraction has the same
    # rank as the descended form because the coefficient map is onto.
    k = len(cols[0])
    mon = list(combinations_with_replacement(range(k), t-1))
    return [[sum(w*c[i]*prod(c[h] for h in js)
                 for w, c in zip(weights, cols)) % q
             for js in mon] for i in range(k)]


def distance_three(cols, rho, q):
    for size in [1, 2]:
        for block in combinations(cols, size):
            if rank(block, q) != rank([c[:rho] for c in block], q):
                return False
    return True


def project(cols, weights, rho, t, q, r, pivots, magic):
    n = len(cols)
    assert all(w % q for w in weights)
    assert len(pivots) == r-2
    rows = [list(u) for u in zip(*cols)]
    for h, j in enumerate(pivots):
        i = next(i for i in range(h, rho) if rows[i][j] % q)
        rows[i], rows[h] = rows[h], rows[i]
        inv = pow(rows[h][j], -1, q)
        rows[h] = [(a * inv) % q for a in rows[h]]
        for k, row in enumerate(rows):
            if k != h:
                rows[k] = [(a - row[j]*b) % q for a, b in zip(row, rows[h])]
    keep = [i for i in range(n) if i not in pivots]
    short = list(zip(*rows_at(rows[len(pivots):], keep)))
    w = [weights[i] for i in keep]
    u = rho-len(pivots)
    assert rank(short, q) == u+magic and distance_three(short, u, q)
    mat = form_matrix(short, w, t, q)
    assert rank(mat[:u], q) == 0 and rank(mat, q) == magic
    merged = {}
    for c, v in zip(short, w):
        scale = next((x for x in c[:u] if x), 0)
        if not scale:
            assert not any(c)
            continue
        norm = tuple(x*pow(scale, -1, q) % q for x in c)
        merged[norm] = (merged.get(norm, 0) + v*scale**t) % q
    assert len({key[:u] for key in merged}) == len(merged)
    out = [key for key in merged if merged[key]]
    assert (t-1)*magic+t+2 <= len(out) <= (q**u-1)//(q-1)
    assert distance_three(out, u, q)
    assert form_matrix(out, [merged[c] for c in out], t, q) == mat
    return len(out), len(merged)-len(out)


def example(label, q, t, r, rho, cols, weights, magic, expected):
    n = len(cols)
    assert len(weights) == n
    assert rank(cols, q) == rho+magic == len(cols[0])
    mat = form_matrix(cols, weights, t, q)
    assert rank(mat[:rho], q) == 0 and rank(mat, q) == magic
    # Find the actual distance by comparing all restrictions until failure.
    dz = next(h for h in range(1, n+1) if any(
        rank(z, q) != rank([c[:rho] for c in z], q)
        for z in combinations(cols, h)))
    assert dz == r+1
    s = n-((t-1)*magic+t*r-(t-2))
    assert s >= 0 and (t-1)*magic+t+2 <= (q**(2+s//t)-1)//(q-1)
    if q == 2:
        assert n >= r-2 + 2**(t+1)-1
        if n == r-2 + 2**(t+1)-1:
            assert magic == 1
    if t == 3 and s <= 2:
        D = 2*(magic+r)
        assert n >= sum((D+q**j-1)//q**j for j in range(r))
        d_rad = min(sum(sum(a*b for a,b in zip(coeff,c)) % q != 0
                        for c in cols) for coeff in product(range(q), repeat=rho)
                    if any(coeff))
        assert d_rad >= D  # these examples have one full active block
    count = 0
    for pivots in combinations(range(n), r-2):
        if rank([cols[j][:rho] for j in pivots], q) != r-2:
            continue
        assert project(cols, weights, rho, t, q, r, pivots, magic) == expected
        count += 1
    assert count
    print(label, "n", n, "dZ", dz, "magic", magic, "defect", s,
          "pivot choices", count, "retained / cancelled classes", expected)


f7 = [(1,x,x*x % 7) for x in range(7)]
example("scaled copy", 7, 3, 2, 2, f7+[(3,0,0)], [2]+[1]*7, 1, (7,0))
example("zero sum", 7, 3, 2, 2, f7+[(0,1,0),(0,3,0)], [1]*9, 1, (7,1))
assert not distance_three(f7+[(3,0,1)], 2, 7)
f13 = [tuple(pow(x,i,13) for i in range(5)) for x in range(13)]
example("two pivots", 13, 3, 4, 4, f13, [1]*13, 1, (11,0))
double = [(a,b,0,0,c,0) for a,b,c in f7]+[(0,0,a,b,0,c) for a,b,c in f7]
example("two active blocks", 7, 3, 2, 4, double, [1]*14, 2, (14,0))
for t in (3,4):
    pts = [p+(1,) for p in product((0,1), repeat=t+1) if any(p)]
    example("binary degree "+str(t), 2, t, 2, t+1, pts, [1]*len(pts), 1, (len(pts),0))
print("A false proportionality of outer columns was rejected.")

# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from itertools import product
from collections import Counter, defaultdict

# Each parallel pair has one color by zero winding.
states = [s for s in product(range(3), repeat=4) if Counter(s[:2]) == Counter(s[2:])]
h = len(states)
V = list(product(range(2), repeat=2))
G = []
for y, x in V:
    rows = defaultdict(set)
    for t, s in enumerate(states):
        if s[y] == s[2 + x]:
            key = s[1 - y], s[3 - x]
            assert key[0] == key[1]
            rows[key[0]].add(t)
    G.append([rows[k] for k in range(3)])
for i, j, k, l in product(range(4), range(4), range(3), range(3)):
    dist = sum(a != b for a, b in zip(V[i], V[j]))
    assert len(G[i][k] & G[j][l]) == [3 * (k == l), int(k == l), 1][dist]


def add(basis, vec):
    v = {i: F(x) for i, x in enumerate(vec) if x}
    while v:
        i = min(v)
        a = v[i]
        if i not in basis:
            basis[i] = {j: b / a for j, b in v.items()}
            return True
        for j, b in basis[i].items():
            v[j] = v.get(j, 0) - a * b
            if not v[j]:
                del v[j]
    return False


cols = {}
for groups in G:
    for g in groups:
        add(cols, [i in g for i in range(h)])
basis = {}
words = [[int(i == j) for i in range(h) for j in range(h)]]
add(basis, words[0])
for w in words:
    for groups in G:
        v = [0] * (h * h)
        for g in groups:
            for j in range(h):
                val = sum(w[i * h + j] for i in g)
                for i in g:
                    v[i * h + j] = val
        if add(basis, v):
            words.append(v)
print("L2 configurations", h, "kernel", h - len(cols), "word rank", len(basis))
assert (h, h - len(cols), len(basis)) == (15, 5, 21)
L = 4
black = [(x, y) for x, y in product(range(L), repeat=2) if (x + y) % 2 == 0]
choices = []
for x, y in black:
    skip = ((x + y) // 2) % 2 + ((x - y) // 2) % 2
    choices.append([i for i in range(3) if i != skip])
rows = defaultdict(int)
for bits in product(range(2), repeat=len(black)):
    colors = {pt: pair[b] for pt, pair, b in zip(black, choices, bits)}
    for x, y in product(range(L), repeat=2):
        if (x, y) in colors:
            continue
        incident = {
            colors[(x + i) % L, (y + j) % L] for i, j in [(1, 0), (-1, 0), (0, 1), (0, -1)]
        }
        assert len(incident) > 1
    for v in black:
        rows[v, tuple(c for w, c in colors.items() if w != v)] += (-1) ** sum(bits)
assert not any(rows.values())
print("L4 supported colorings", 2 ** len(black), "cancelling rows", len(rows))

# Nondegenerate torus
# Exact L=4 zero-charge verifier. See proof.md for the label convention.
# No eigensolver, random choices, or stored overlap/word matrices are needed.
# The only supplied array data are the sparse rational projection numerators.

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from itertools import permutations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

L = 4


# Opposite pairs in a four-cycle must have equal multisets.
def closed(w):
    return sorted(w[::2]) == sorted(w[1::2])


r = range(L)
lines = list(product(range(3), repeat=L))
band = defaultdict(list)
for h in filter(closed, lines):
    for v in lines:
        if not all(c in (v[i], v[(i + 1) % 4]) for i, c in enumerate(h)):
            continue
        t = tuple(v[i] + v[(i + 1) % 4] - c for i, c in enumerate(h))
        assert closed(t)
        band[h].append((t, v))


# The sorted alternating pairs agree precisely at zero winding.
# The two vertical edges and top edge determine each bottom edge.
def enumerate_sector():
    for h in band:
        for h1, v0 in band[h]:
            for h2, v1 in band[h1]:
                for h3, v2 in band[h2]:
                    for h4, v3 in band[h3]:
                        if h4 == h and closed((v0[0], v1[0], v2[0], v3[0])):
                            yield h + h1 + h2 + h3 + v0 + v1 + v2 + v3


states = list(enumerate_sector())
where = {s: i for i, s in enumerate(states)}
N = len(states)
stars = []
for y, x in product(r, repeat=2):
    stars.append((4 * y + x, 4 * y + (x - 1) % 4, 16 + 4 * y + x, 16 + 4 * ((y - 1) % 4) + x))
groups = []
links = [[] for _ in states]
for z, edges in enumerate(stars):
    g = []
    for i, s in enumerate(states):
        if any(s[j] for j in edges):
            continue
        row = [i]
        for c in (1, 2):
            t = list(s)
            for j in edges:
                t[j] = c
            row.append(where[tuple(t)])
        g.append(tuple(row))
        for x in row:
            links[x].append((z, row))
    groups.append(g)


def components():
    seen = set()
    for i in range(N):
        if i in seen:
            continue
        seen.add(i)
        p = [i]
        for j in p:
            for z, e in links[j]:
                for w in e:
                    if w not in seen:
                        seen.add(w)
                        p.append(w)
        yield p


cmps = list(components())
assert N == len(where) == 21759
assert len(cmps) == 1 and all(len(g) == 3207 for g in groups)
assert min(map(len, links)) == 2
for s in states:
    assert all(closed(s[j : j + 4]) for j in range(0, 16, 4))
    assert all(closed(s[16 + j :: 4]) for j in range(4))
    assert all(
        sorted([s[4 * i + j], s[4 * ((i + 1) % 4) + j]])
        == sorted([s[16 + 4 * i + j], s[16 + 4 * i + (j + 1) % 4]])
        for i, j in product(r, repeat=2)
    )
print("L=4 zero charge, configurations", N, "classical components", len(cmps))


# Check the frozen dimension in two ways.
def labels(z):
    x, y = z % 4, z // 4
    return (min(x, 4 - x) + min(y, 4 - y)) % 3


assert all(
    labels(z) != labels(t)
    for z in range(16)
    for t in range(z)
    if set(stars[z]) & set(stars[t])
)
lead = [labels(z) for z in range(16)]
print("leading colors", lead)
dark = [i for i in range(N) if all(i != e[lead[z]] for z, e in links[i])]
print("nullity", len(dark), "rank", N - len(dark))
assert len(dark) == 1253
A = [
    sum(1 << k for k in range(16) if k != z and set(stars[z]) & set(stars[k]))
    for z in range(16)
]


def indep(m):
    s = m
    while s:
        i = s & -s
        if A[i.bit_length() - 1] & m:
            return False
        s -= i
    return True


h = Counter(sum(1 << k for k, e in li) for li in links)
nm = Counter()
for mask in range(1 << 16):
    if not indep(mask):
        continue
    r = mask.bit_count()
    t = sum(cnt for act, cnt in h.items() if mask & act == mask)
    assert t % 3**r == 0
    nm[r] += t // 3**r
print("IE coefficients", dict(nm))
print("IE total", sum((-1) ** k * z for k, z in nm.items()))
assert sum((-1) ** k * z for k, z in nm.items()) == len(dark)

# Frames for the two commuting families.
BB = [z for z in range(16) if z % 2 == z // 4 % 2]
WW = [z for z in range(16) if z not in BB]


def build(H):
    ind = np.array(
        [sum(1 << H.index(k) for k, e in links[i] if k in H and i == e[0]) for i in range(N)]
    )
    order = np.argsort(ind, kind="stable")
    ptr = np.searchsorted(np.sort(ind), np.arange(257))
    cols = order[ptr[1] :]
    # Each local change of basis has columns (1,1,1), (1,-1,0),
    # (1,1,-2) on every three-color completion. It fixes inactive states.
    Y = sp.eye(N, format="csr", dtype=np.int32)[:, cols]
    for z in H:
        g = np.asarray(groups[z])
        i, j = (
            np.r_[g[:, 0], g[:, 0], g[:, 1], g[:, 1], g[:, 1], g[:, 2], g[:, 2]],
            np.r_[g[:, 1], g[:, 2], g[:, 0], g[:, 1], g[:, 2], g[:, 0], g[:, 2]],
        )
        val = np.zeros(i.shape, dtype=np.int32).reshape(7, -1)
        val[:] = np.array([1, 1, 1, -2, 1, 1, -3])[:, None]
        L = sp.eye(N, dtype=np.int32, format="csr") + sp.csr_matrix(
            (val.ravel().astype(np.int32), (i, j)), shape=(N, N)
        )
        Y = L @ Y
    Y.eliminate_zeros()
    Y.sort_indices()
    t = ptr[1:] - ptr[1]
    d = np.asarray(Y.power(2).sum(axis=0)).ravel().astype(np.int64)
    assert Y.shape == (21759, 12089) and t.size == 256 and np.all(np.diff(t) > 0)
    assert abs(Y.data).max() <= 128 and max(d) <= 839808
    assert np.all(d > 0)
    return Y, t, d


# Exact candidate projectors. B is defined as their complement.
K = 52416
assert K == 4032 * 13


def read():
    f = np.load(Path(__file__).with_name("cert.npz"), allow_pickle=False)
    a = {}
    for k in "ACDEZ":
        a[k] = []
        for side in "BW":
            m = k + side
            P = sp.csr_matrix(
                (
                    f[m + "x"].astype(np.int64),
                    f[m + "i"].astype(np.int32),
                    f[m + "p"].astype(np.int32),
                ),
                shape=(12089, 12089),
            )
            P.check_format(full_check=True)
            assert P.has_canonical_format
            assert abs(P.data).max() <= 400000
            a[k].append(P)
    a["B"] = [
        sp.eye(12089, format="csr", dtype=np.int64) * K - sum(a[s][v] for s in "ACDEZ")
        for v in range(2)
    ]
    return a


def masks(ptr):
    return np.repeat(np.arange(1, 256), np.diff(ptr))


def ranks(A, p):
    z = np.add.reduceat(A.diagonal(), p[:-1])
    assert np.all(z % K == 0)
    return np.r_[0, z // K]


def inspect(a, u, v, f, d):
    for side, p, g in [(0, u, f), (1, v, d)]:
        j = masks(p)
        for k in a:
            Q = a[k][side]
            assert np.max(np.diff(p)) == 614 and abs(Q.data).max() <= 400000
            t, l = Q.nonzero()
            assert np.all(j[t] == j[l])
            assert (
                sp.diags(g, format="csr", dtype=np.int64) @ Q
                - Q.T @ sp.diags(g, format="csr", dtype=np.int64)
            ).nnz == 0
            assert (Q @ Q - K * Q).nnz == 0
            r = ranks(Q, p)
            assert np.all((0 <= r[1:]) & (r[1:] <= np.diff(p)))
            if k == "Z":
                assert np.array_equal(
                    np.flatnonzero(r), [1, 2, 4, 8, 16, 18, 32, 33, 64, 72, 128, 132]
                )
                assert all(
                    r[i] == (12 if int(i).bit_count() == 1 else 6) for i in np.flatnonzero(r)
                )
        print("mask 1 ranks", side, [int(ranks(a[k][side], p)[1]) for k in "ABCDEZ"])
    assert [int(ranks(a[k][0], u)[1]) for k in "ABCDEZ"] == [71, 344, 87, 52, 48, 12]


# Alternating sum over independent subsets meeting both sublattices.
def coefficient():
    def adj(z, t):
        i, j = divmod(z, 4)
        x, y = divmod(t, 4)
        return (i == x and (j - y) % 2 == 1) or (j == y and (i - x) % 2 == 1)

    B = [z for z in range(16) if (z + z // 4) % 2 == 0]
    W = [z for z in range(16) if z not in B]
    nb = [sum(2**j for j, x in enumerate(W) if adj(z, x)) for z in B]
    A = np.zeros((256, 256), dtype=np.int64)
    for k in range(1, 256):
        z = 0
        for t in range(8):
            if (k >> t) & 1:
                z |= nb[t]
        A[k] = (-1) ** (k.bit_count() + 1) * ((np.arange(256) & (255 - z)) != 0).astype(
            np.int64
        )
    # Subset zeta transform on the first mask index.
    for j in range(8):
        i = np.where(np.arange(256) & (1 << j))[0]
        A[i] += A[i - (1 << j)]
    return A


def transport(a, u, v, f, d, U):
    # Equality of transport is tested over the integers. Only the
    # separate mixed trace computation uses residues modulo p.
    p = 65537
    iv = np.array([pow(int(x), -1, p) for x in f])
    iw = np.array([pow(int(x), -1, p) for x in d])
    ind = coefficient()
    right = masks(v)
    assert abs(U.data).max() <= 16386 and abs(ind).max() <= 8
    print("cross Gram, nonzeros", U.nnz, flush=True)
    totals = {k: 0 for k in a}
    for j in range(1, 256):
        s = slice(u[j - 1], u[j])
        V = U[s].astype(np.int64)
        b = np.arange(V.shape[0]).repeat(np.diff(V.indptr))
        c = V.indices
        w = ((V.data * iw[c]) % p * iv[s][b]) % p * ind[j, right[c]] % p
        for k, (P, Q) in a.items():
            if k == "B":
                continue  # complement of the five verified projections
            Y = P[s, s].T.tocsr() @ V
            D = V @ Q
            assert (Y - D).nnz == 0, (j, k)
            if k == "Z":
                assert Y.nnz == 0
            z = Y.toarray()[b, c] % p
            totals[k] += int(np.dot(z, w)) % p
    sizes = {}
    for k in "ACDEZ":
        P, Q = a[k]
        mixed = totals[k] * pow(K, -1, p) % p
        x = int(sum(ranks(P, u)))
        y = int(sum(ranks(Q, v)))
        sizes[k] = (x + y - mixed) % p
        print(
            k, "two frame ranks", x, y, "intersection", x + y - sizes[k], "physical", sizes[k]
        )
    sizes["B"] = N - len(dark) - sum(sizes.values())
    assert sizes == dict(A=2750, B=12264, C=1872, D=1690, E=1690, Z=240)
    print("B by subtraction", sizes["B"])


# Modular generation. Only lower rank bounds are inferred by reduction.
prime = 65537


def rankmod(v, goal=None):
    q = (v % prime).copy()
    m, n = q.shape
    i = 0
    for j in range(n):
        rows = np.flatnonzero(q[i:, j])
        if not len(rows):
            continue
        k = i + int(rows[0])
        q[[i, k]] = q[[k, i]]
        e = pow(int(q[i, j]), -1, prime) * q[i, j:] % prime
        q[i + 1 :, j:] = (q[i + 1 :, j:] - q[i + 1 :, j, None] * e) % prime
        i += 1
        if i == m or i == goal:
            return i
    return i


def lift(H, W):
    # Fast exact multiplication by the transposed frame, reduced mod p.
    s = np.array(
        [sum(1 << H.index(k) for k, e in links[i] if k in H and i == e[0]) for i in range(N)]
    )
    ord = np.argsort(s, kind="stable")
    X = W.copy()
    for z in H:
        i, j, k = np.asarray(groups[z]).T
        a, b, c = X[i], X[j], X[k]
        X[i], X[j], X[k] = a + b + c, a - b, a + b - 2 * c
    return X[ord[np.count_nonzero(s == 0) :]] % prime


def choose(X):
    cols = []
    for j in range(X.shape[1]):
        if rankmod(X[:, cols + [j]]) > len(cols):
            cols.append(j)
    return X[:, cols]


def paths(slab, n):
    G = np.asarray(groups)
    W = slab % prime
    words = [W]
    # use a fixed explicit coefficient schedule
    r = 7
    for j in range(n - 1):
        Z = np.zeros_like(W)
        for t in range(16):
            r = r * 48271 % 2147483647
            a, b, c = G[t].T
            v = (W[a] + W[b] + W[c]) * (r % prime)
            Z[a] += v
            Z[b] += v
            Z[c] += v
        W = Z % prime
        words.append(W)
    return np.hstack(words)


def checkreach(L, M, u, v):
    for k, i, steps in [
        ("A", 255, 97),
        ("B", 254, 200),
        ("D", 226, 74),
        ("E", 252, 74),
        ("C", 224, 46),
    ]:
        sl = slice(u[i - 1], u[i])
        P = M[k][0][sl, sl].toarray()
        V = choose(P)
        assert V.shape[1] == {"A": 1, "B": 2, "C": 3, "D": 1, "E": 1}[k]
        assert int(P.trace()) == K * V.shape[1]
        if k == "B":
            assert P.shape == (2, 2)
        print("seed", k, "mask", i, "rank", V.shape[1], "trials", steps, flush=True)
        W = paths(L[:, sl] @ V, steps)
        for side, (p, H, Q) in enumerate(zip([u, v], [BB, WW], M[k])):
            X = lift(H, W)
            r = ranks(Q, p)
            failures = []
            for j in range(1, 256):
                if not r[j]:
                    continue
                s = slice(p[j - 1], p[j])
                d = rankmod(X[s].T, int(r[j]))
                if d != r[j]:
                    failures.append((j, int(r[j]), d))
            assert not failures, (k, side, failures[:10])


# Splitting and equivalences in the three-copy component.
def tri(L, P, Q, u, v, Y):
    # Y=U times Q. No diagonalization.
    i = P.diagonal() > 0
    j = Q.diagonal() > 0
    D = np.r_[i, j]
    W = sp.bmat([[P, Y], [Y.T, Q]], format="csr")
    n, comp = connected_components(W[D, :][:, D], directed=False)
    assert n == 3
    z = np.full(len(D), -1)
    z[D] = comp
    roots = []
    sl = slice(u[223], u[224])
    for k in range(3):
        root = P[sl, sl].toarray()
        mask = z[sl] == k
        root[~mask] = 0
        assert root.trace() == K
        V = choose(root)
        assert V.shape[1] == 1
        vec = (L[:, sl] @ V)[:, 0]
        vec = vec // np.gcd.reduce(abs(vec))
        roots.append(vec)
        print(
            "C component",
            k,
            "support",
            sum(mask),
            "rank total",
            np.r_[P.diagonal(), Q.diagonal()][z == k].sum() // K,
        )
    R = np.stack(roots, axis=1)
    assert abs(R).max() <= 256
    seen = np.zeros((3, 3), dtype=bool)
    for perm in permutations(range(3)):
        ix = [where[tuple(perm[x] for x in s)] for s in states]
        t = R.T @ R[ix]
        seen |= t != 0
    print("reachable", seen.astype(int).tolist())
    assert seen.all()


def main4():
    L, u, f = build(BB)
    R, v, d = build(WW)
    a = read()
    inspect(a, u, v, f, d)
    checkreach(L, a, u, v)
    print("all mask rank tests passed", flush=True)
    U = (L.T @ R).tocsr()
    U.eliminate_zeros()
    del R
    transport(a, u, v, f, d, U)
    P, Q = a["C"]
    tri(L, P, Q, u, v, U.astype(np.int64) @ Q)
    print("dimension, multiplicity, number of types")
    print("null 1 1253 1")
    print("single site 1 12 16")
    print("antipodes 1 6 8")
    print("A 2750 1 1")
    print("B 6132 2 1")
    print("C 624 3 1")
    print("D and E 1690 1 2")
    assert 1253 + 12 * 16 + 6 * 8 + 2750 + 6132 * 2 + 624 * 3 + 1690 * 2 == N


main4()

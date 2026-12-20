import itertools as it
from collections import Counter
A = [27, 1, 2]
B = [0, 6, 21]

def add(q, u):
    return (q // 3 + u // 3) % 15 * 3 + (q + u) % 3

def inv(q):
    return (-q // 3 if q % 3 == 0 else -(q // 3)) % 15 * 3 + -q % 3

def tr(q, u):
    return q // 45 * 45 + add(q % 45, u)

def mask(qs):
    return sum((1 << q for q in qs))

def bits(w):
    while w:
        k = w & -w
        yield (k.bit_length() - 1)
        w -= k

def red(w):
    while w and w.bit_length() in piv:
        w ^= piv[w.bit_length()]
    return w
xs = [tr(a, 0) for a in A] + [45 + b for b in B]
zs = [inv(b) for b in B] + [45 + inv(a) for a in A]
X = [[tr(q, u) for q in xs] for u in range(45)]
Z = [[tr(q, u) for q in zs] for u in range(45)]
piv = {}
for xx in X:
    w = red(mask(xx))
    if w:
        piv[w.bit_length()] = w
check = [mask(zz) for zz in Z]
col = [mask((z for z in range(45) if q in Z[z])) for q in range(90)]

def syn(w):
    s = 0
    for i in bits(w):
        s ^= col[i]
    return s

def dfs(w, s, f, n):
    if not s:
        if red(w):
            yield w
        return
    if s.bit_count() > 3 * n:
        return
    u = check[(s & -s).bit_length() - 1] & ~f
    while u:
        k = u & -u
        f |= k
        u -= k
        yield from dfs(w | k, s ^ col[k.bit_length() - 1], f, n - 1)
if __name__ == '__main__':
    print(xs, zs, len(piv), flush=True)
    out = set()
    for q in [0, 45]:
        sol = list(dfs(1 << q, col[q], 1 << q, 9))
        print(q, len(sol), Counter((w.bit_count() for w in sol)), flush=True)
        for w in sol:
            for u in range(45):
                out.add(mask((tr(t, u) for t in bits(w))))
    print(len(out))
    with open('words', 'w') as fp:
        for w in sorted(out):
            print(w, file=fp)
    for e in [2, 3]:
        print(Counter((tuple((i for i, x in enumerate(xs) if w >> x & 1)) for w in out if (w & mask(xs)).bit_count() == e)))

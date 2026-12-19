from moments import *


def extra(d, eq, ge):
    def aff(b, k):
        if b == 0:
            return (0, [(0, 1)])
        if k == 2:
            return (1, [(0, -2), (b, -2)])
        return 0, [(b * k, 2)]

    def op(b, k, l, x, y, z, w):
        u, A = aff(b, k)
        v, B = aff(b, l)
        r = Counter()
        if x == y and z == w:
            r[0] += u * v
            for e, c in A:
                r.update({j: c * v * t for j, t in mu(x ^ e).items()})
            for f, c in B:
                r.update({j: c * u * t for j, t in mu(z ^ f).items()})
        for e, c in A:
            for f, t in B:
                j = V(x ^ e, y ^ e, z ^ f, w ^ f)
                if j:
                    r[j] += c * t
        return r

    blocks = []

    def add(bl):
        if len(bl) < 2:
            return
        blocks.append(bl)

    for b in [0] + [1 << a.index(i) for i in sorted(set(a))]:
        if b and "puncture" not in sys.argv:
            continue
        HH = [x for x in H if x & b == 0]
        pp = [p for p in perm if (p[b] ^ p[0]) == b]
        for s in range(3 if b == 0 else 2):

            def group(x, y):
                return (
                    (x ^ y, (x & y) if s == 0 else x & ~y, ch[x], ch[y])
                    if s < 2
                    else (x ^ y, x & ~y)
                )

            groups = defaultdict(list)
            for x, y in it.product(HH, repeat=2):
                if s == 2 and ch[x] != ch[y]:
                    continue
                groups[group(x, y)].append((x, y))
            seen = set()
            for t, L in groups.items():
                if len(L) < 2 or t in seen:
                    continue
                stack = [t]
                seen.add(t)
                while stack:
                    x, y = groups[stack.pop()][0]
                    for p in pp:
                        new = group(p[x] & ~b, p[y] & ~b)
                        if new not in seen:
                            seen.add(new)
                            stack.append(new)
                for k, l in ([(0, 0)] if not b else [(0, 2), (1, 2), (2, 2)]):

                    def row(x, y, z, w):
                        if s == 0:
                            return op(b, k, l, x, z, y, w)
                        if s == 1:
                            return op(b, k, l, x, z, w, y)
                        return op(b, k, l, x, y, w, z)

                    B = [[row(x, y, z, w) for z, w in L] for x, y in L]
                    add(B)
                    if b and s == 0 and k == l == 2:
                        t1 = ch[L[0][0]]
                        t2 = ch[L[0][1]]
                        if (
                            t1 == t2
                            and len(fibre(b, t1))
                            - d[t1]
                            - d[(t1 + a[b.bit_length() - 1]) % M]
                            <= 1
                        ):
                            for u, (x, y) in enumerate(L):
                                for v, (z, w) in enumerate(L):
                                    if u <= v:
                                        eq.append(
                                            plus((1, B[u][v]), (-1, row(x, y, w, z)))
                                        )
    import moments

    F = moments.size

    def assemble():
        off = []
        rr = []
        cc = []
        vv = []
        i = 0
        for B in blocks:
            off.append((i, len(B)))
            for row in B:
                for q in row:
                    for j, v in q.items():
                        if v:
                            rr.append(i)
                            cc.append(j)
                            vv.append(v)
                    i += 1
        return off, sp.csr_matrix((vv, (rr, cc)), (i, F))

    off, G = assemble()
    A = mats(eq)
    B = -mats(ge)
    print(
        "setup",
        len(blocks),
        G.shape,
        A.shape,
        B.shape,
        round(time() - start, 1),
        flush=True,
    )
    import conic

    return conic.run(A, B, off, G)

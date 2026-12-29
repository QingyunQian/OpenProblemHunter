"""Exact finite diagnostics for abelian kernels and the random prefix lemma."""
from itertools import product
from collections import Counter
from math import prod


def rotate(E):
    # Every nonzero vector, every invertible two by two matrix.
    matrices = [(a,b,c,d) for a,b,c,d in product(range(E), repeat=4)
                if (a*d-b*c) % 2]
    assert len(matrices) == 6*(E//2)**4
    worst = 0
    for x,y in product(range(E), repeat=2):
        if x == y == 0:
            continue
        count = 0
        for a,b,c,d in matrices:
            u, v = (a*x+b*y) % E, (c*x+d*y) % E
            assert u or v
            count += not u
        assert count*3 <= len(matrices)
        worst = max(worst, count)
    print(f"Z/{E} rotations={len(matrices)} differences={E**2-1}",
          f"max_loss={worst}/{len(matrices)}")


def duality(orders):
    E = max(orders)
    points = list(product(*(range(m) for m in orders)))
    n = prod(orders)
    add = [[points.index(tuple((x+y)%m for x,y,m in zip(a,b,orders)))
            for a in points] for b in points]
    chi = [tuple(sum(x*y*(E//m) for x,y,m in zip(a,b,orders)) % E
                 for a in points) for b in points]
    assert len(set(chi)) == n
    for i in range(1,n):
        assert 2*sum(f[i]==0 for f in chi) <= n
    kernels = {tuple(i for i in range(n) if not f[i] and not g[i])
               for f in chi for g in chi}
    for H in sorted(kernels):
        restricted = Counter(tuple(f[i] for i in H) for f in chi)
        assert len(restricted) == len(H)
        assert set(restricted.values()) == {n//len(H)}
        # Only odd points survive parity compression. F=1+x+y
        # with x,y generating the two cyclic factors.
        x,y = points.index((1,0)), points.index((0,1))
        def step(s):
            return {add[x][j] for j in s} ^ {add[y][j] for j in s}
        p = (n//len(H)).bit_length()-1
        residual = set(H)
        for _ in range((E-1)*p+1):
            residual = step(residual)
        assert not residual
    print(f"A={orders} joint kernels={len(kernels)} uniform restrictions and nilpotence OK")


def parity_events():
    # Full parity coarsening test at A=Z/4 x Z/2, all supports and pairs.
    pts = list(product(range(4), range(2)))
    chars = [[(a*x+2*b*y)%4 for x,y in pts] for a,b in pts]
    total = 0
    for support in range(1<<len(pts)):
        S = [i for i in range(len(pts)) if (support >> i) & 1]
        for f,g in product(chars, repeat=2):
            odd = {pair for pair,c in Counter((f[i],g[i]) for i in S).items() if c%2}
            prefix = {h for h,c in Counter(f[i] for i in S).items() if c%2}
            assert len(prefix) <= len(odd)
            assert (len(prefix)==len(odd)) == (len({a for a,b in odd})==len(odd))
            total += 1
    print(f"joint projection trials={total}")


if __name__ == "__main__":
    assert __debug__
    for e in (2,4,8):
        rotate(e)
        duality((e, max(2,e//2)))
    parity_events()
    print("OK")

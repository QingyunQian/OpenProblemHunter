"""Wen plaquette rank, signed relation, two sector seeds and local images."""
from itertools import product


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length()
            if k in pivots:
                row ^= pivots[k]
            else:
                pivots[k] = row
                break
    return len(pivots)


def verify(n, skew):
    w, h = 2*n + (not skew), 2*n
    m = w*h
    def bit(i,j):
        return 1 << ((i % w)+w*((j-skew*(i//w))%h))
    def mask(i,j):
        return bit(i,j)^bit(i+1,j+1), bit(i+1,j)^bit(i,j+1)
    g = [mask(i,j) for i,j in product(range(w),range(h))]
    assert rank(x|(z<<m) for x,z in g) == m-1
    assert rank(x for x,z in g) == m-1
    X = Z = phase = 0
    for i,(x,z) in enumerate(g):
        assert all(bin(x&v).count('1')%2 == bin(z&u).count('1')%2
                   for u,v in g[:i])
        phase ^= bin(Z&x).count('1')%2
        X ^= x
        Z ^= z
    assert X == Z == phase == 0
    q,r = mask(0,0)
    # One flipped seed and zero have different parity. Every plaquette preserves it.
    assert all(bin(x).count('1')%2==0 for x,z in g)
    # Pauli centralizer supported on one plaquette has dimension one mod phases.
    patch = q|r
    assert rank((z&patch)|((x&patch)<<m) for x,z in g)==7
    # Local PEPS image. Each neighboring bit occurs once if it touches
    # one corner, and is kept equal across a shared edge.
    neighbors = [(x&patch,z&patch) for x,z in g[1:] if (x|z)&patch]
    assert len(neighbors)==8
    cosets = set()
    for v in product(range(2),repeat=8):
        b = 0
        for c,(x,z) in zip(v,neighbors):
            if c:
                b ^= x
        cosets.add(min(b,b^q))
    assert len(cosets)==8
    print('skew' if skew else 'rect', n, 'sites',m,'rank',m-1,
          'positive relation, local image rank',len(cosets))


for n in (3,4,5,6,8,10):
    for skew in (False,True):
        verify(n,skew)
print('PASS')

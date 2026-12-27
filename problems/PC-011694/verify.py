"""Exact finite regression for PC-11694. Python 3.10 or newer."""
from fractions import Fraction
from itertools import product


def symplectic(a, b):
    return ((a & (b >> 3)).bit_count() + ((a >> 3) & b).bit_count()) & 1


def isotropic_spaces():
    layer = {frozenset([0])}
    for _ in range(4):
        yield from layer
        new = set()
        for group in layer:
            for p in range(1, 64):
                if p not in group and all(symplectic(p,q) == 0 for q in group):
                    new.add(group | frozenset(p ^ q for q in group))
        layer = new
    assert not layer


def recovery():
    A, B, C = 9, 18, 36
    total = bad = 0
    for group in isotropic_spaces():
        total += 1
        ab = {p for p in group if not p & C}
        bc = {p for p in group if not p & A}
        both = {p ^ q for p in ab for q in bc}
        Ibits = (len(group) * len(ab & bc)).bit_length() - (len(ab)*len(bc)).bit_length()
        assert Ibits == len(group).bit_length() - len(both).bit_length()
        assert (Ibits == 0) == (both == group)
        if Ibits:
            bad += 1
            projected = {p & A for p in ab}
            assert all((p & A) not in projected for p in group - both)
    print(f"isotropic spaces={total}, positive CMI={bad}")


def arcs():
    ring = [(-1,-1),(-1,0),(-1,1),(0,1),(1,1),(1,0),(1,-1),(0,-1)]
    count = 0
    for rows,cols in product(range(1,10), repeat=2):
        cells = list(product(range(rows),range(cols)))
        for x in cells:
            for w in range(2,6):
                past = [y for y in cells if y < x and max(abs(a-b) for a,b in zip(x,y)) <= w+1]
                for i,y in enumerate(past):
                    if i == 0:
                        continue
                    mask = [(y[0]+a,y[1]+b) in past[:i] for a,b in ring]
                    assert sum(mask[k] != mask[k-1] for k in range(8)) == 2
                    assert any(mask[1::2]) and not all(mask[1::2])
                    count += 1
    print(f"nonempty split collars={count}")


def moments():
    # A stabilizer projector on m constrained qubits mixed with white noise.
    count = 0
    for m in [1,2,5,10,50,500]:
        for p in [Fraction(1,10**i) for i in [4,6,9,12]]:
            h = 1 << m
            s = 1+(h-1)*(1-p)**2
            kappa = 1-(1+(h-1)*(1-p)**4)/s
            assert 0 < kappa < Fraction(1,1000)
            assert h >= (1-16*kappa)*s
            assert h <= Fraction(4,3)*s
            assert 1 - (1 + (h-1)*(1-p))/h <= 2*kappa
            distance = 2*p*(1-Fraction(1,h))
            assert distance**2 <= 64*kappa
            count += 1
    print(f"rational moment examples={count}")


if __name__ == "__main__":
    recovery()
    arcs()
    moments()

def weyl_checks():
    # Include non-free isotropic subgroups, e.g. 2 Z4 x 2 Z4.
    total = noncyclic = 0
    for d in (2,3,4,5,6,8,9,10,12):
        def bracket(u,v):
            return (u[0]*v[1]-u[1]*v[0]) % d
        labels = list(product(range(d), repeat=2))
        layers = {frozenset([(0,0)])}
        seen = set()
        while layers:
            H = layers.pop()
            if H in seen:
                continue
            seen.add(H)
            dual = {v for v in labels if all(bracket(t,v)==0 for t in H)}
            assert len(H)*len(dual) == d*d
            assert H <= dual
            assert d % len(H) == 0
            cyclic = False
            for v in H:
                if len({((a*v[0])%d,(a*v[1])%d) for a in range(d)}) == len(H):
                    cyclic = True
                    break
            noncyclic += int(not cyclic)
            total += 1
            for v in dual-H:
                bigger = frozenset(((t[0]+a*v[0])%d,(t[1]+a*v[1])%d)
                                   for t in H for a in range(d))
                if bigger not in seen:
                    layers.add(bigger)
        # For every possible nontrivial commutator phase some power
        # has angle between pi/2 and 3*pi/2, using exact integers.
        for j in range(1,d):
            assert any(d <= 4*((j*k)%d) <= 3*d for k in range(d))
    assert noncyclic > 0
    print(f"single-qudit Weyl subgroups={total}, noncyclic={noncyclic}")


if __name__ == "__main__":
    weyl_checks()

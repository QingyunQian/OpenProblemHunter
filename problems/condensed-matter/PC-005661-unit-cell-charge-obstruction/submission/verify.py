"""Exact arithmetic for the exceptional invariant and twist identities."""
from fractions import Fraction as F
from itertools import product


def h(r, s):
    return F((30*r - 29*s)**2-1, 3480)


def spectrum():
    blocks = ((1, 11, 19, 29), (7, 13, 17, 23))
    weights = [(h(r, s), h(r, t)) for r in range(1, 29, 2)
               for block in blocks for s, t in product(block, repeat=2)]
    assert len(weights) == len(set(weights)) == 448
    assert weights.count((0, 0)) == 1
    assert all((a-b).denominator == 1 for a,b in weights)
    assert 1 - F(6, 29*30) == F(144, 145)
    residues = {((30*r-29*s)**2-1) % 1740
                for r in range(1, 29) for s in range(1, 30)}
    assert not any((x-870) % 1740 in residues for x in residues)
    print('Virasoro pairs:', len(weights), 'least positive dimension:',
          min(a+b for a,b in weights if a+b))
    print('Order-two anomalous spin possibilities: 0')


def twists():
    count = 0
    for L in range(3, 13):
        for bits in product(range(2), repeat=L):
            q = sum(bits)
            x = sum(i*b for i,b in enumerate(bits))
            y = sum(i*bits[(i+1) % L] for i in range(L))
            assert (y-x+q) % L == 0
            for k in range(2, min(L, 5)+1):
                local = [sum(bits[(j+i) % L] for i in range(k))
                         for j in range(L)]
                mixed = sum(0 < u < k for u in local)
                assert mixed <= k*min(q, L-q)
                # Check unwrapping even for interactions across the seam.
                for j in range(L):
                    dx = sum(((j+i) % L-i)*bits[(j+i) % L] for i in range(k))
                    assert (dx-j*local[j]) % L == 0
            count += 1
    print('Periodic words checked:', count)
    print('PASS')


if __name__ == '__main__':
    spectrum()
    twists()

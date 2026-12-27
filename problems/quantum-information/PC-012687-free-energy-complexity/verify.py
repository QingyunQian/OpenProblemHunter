"""Finite tests of the reduction, thermal polynomial and AM hash bounds."""
from itertools import product
from fractions import Fraction as F
from math import exp, log, sqrt, ceil

def and_cost(x, y, z):
    return x*y-2*(x+y)*z+3*z

def gates():
    for x,y,z in product(range(2), repeat=3):
        assert and_cost(x,y,z) >= int(z != (x & y))
        assert (and_cost(x,y,z) == 0) == (z == x & y)
    for neg in [0, 1]:
        good = []
        for bits in product(range(2),repeat=6):
            x,y,z = bits[:3]
            value = and_cost(x,y,z)+(1-(z^neg))
            value += sum((x-y)**2 for x,y in zip(bits[:3],bits[3:]))
            if value == 0:
                good.append(bits)
        assert len(good) == (1 if neg == 0 else 3)
        for a,b in product(good, repeat=2):
            assert a == b or sum(u != v for u,v in zip(a,b)) >= 2
    for n in range(1,129):
        L = 1000*(n+1)**2
        assert F(n*n,L-n) < F(1,100)
        assert n*log(2)-(L-n) < log(.01)
    # Exact spectrum of two duplicated bits with a field on both copies.
    L = 1000*9
    low = -8/(L+sqrt(L*L+16))
    high = L-low
    Z = exp(-low)+1+exp(-L)+exp(-high)
    assert 2 <= Z <= 2*exp(.01)+.01

def moments():
    # H=-X+Z on one spin, integer-scaled power with t=32.
    t = 32
    a = ((t-1,1),(1,t+1))
    p = ((1,0),(0,1))
    for step in range(t):
        p = tuple(tuple(sum(p[i][k]*a[k][j] for k in range(2))
                        for j in range(2)) for i in range(2))
    Z = exp(sqrt(2))+exp(-sqrt(2))
    shifted = (p[0][0]+p[1][1])/t**t
    assert exp(-2/t)*Z <= shifted <= Z
    # Enumerate all paths for a nonstoquastic 3-state sign pattern padded to 4.
    g = ((8,1,-1,0),(1,8,1,0),(-1,1,8,0),(0,0,0,8))
    pos = neg = 0
    for labels in product(range(4), repeat=5):
        weight = 1
        for j in range(5):
            weight *= g[labels[j-1]][labels[j]]
        pos += max(0,weight)
        neg += max(0,-weight)
    assert neg and pos-neg == 9**5*2+6**5+8**5

def hashes():
    # All subsets and all affine hashes F_2^3 -> F_2^3.
    seen = [0]*256
    for A in product(range(8),repeat=3):
        table = [sum((bin(x&r).count("1")%2)<<i for i,r in enumerate(A))
                 for x in range(8)]
        for subset in range(256):
            seen[subset] += len({table[x] for x in range(8) if subset>>x & 1})
    for i,v in enumerate(seen):
        n = bin(i).count("1")
        if n >= 2:
            assert F(v,4096) >= F(1,5)
        if n <= 1:
            assert F(v,4096) <= F(1,8)

if __name__ == "__main__":
    gates()
    moments()
    hashes()
    print("PASS AND costs, duplicate encoding, transverse field bounds, two thermal moments, 256 subsets with affine hashing")

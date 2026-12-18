"""Cycle normalization and independent exact checks for PC-12180."""
from fractions import Fraction as Q
from itertools import permutations, combinations, product
from math import comb, factorial as fac


def cycles(p):
    seen = set()
    count = 0
    for i in range(len(p)):
        if i in seen:
            continue
        count += 1
        while i not in seen:
            seen.add(i)
            i = p[i]
    return count


def trace(N,d,k):
    choices = list(combinations(range(N),N//2))
    total = 0
    for pi in permutations(range(2*k)):
        for sets in product(choices,repeat=k):
            for mask in range(1<<k):
                e = 0
                for i in range(N):
                    p = list(pi)
                    for j,S in enumerate(sets):
                        if (mask>>j)&1 and i in S:
                            p[2*j], p[2*j+1] = p[2*j+1],p[2*j]
                    e += cycles(p)
                total += (-1)**mask.bit_count()*d**e
    return Q(total,fac(2*k)*len(choices)**k)


for k in (1,2,3):
    # a = 2|det(coefficients)|^2. Orthogonality of complex monomials
    # gives the sum below after division by the symmetric factorial.
    other = Q(2**k*sum(comb(k,j)**2*fac(j)**2*fac(k-j)**2
                       for j in range(k+1)),fac(2*k))
    z = trace(2,2,k)
    assert z == other and z >= Q(1,2)**k
    print("Bell trace",k,z)
for N in range(2,9):
    for d in (2,3,5):
        D = d**N
        s = d**(N//2)
        assert trace(N,d,1)==Q(D*(D+1-s-D//s),2)
print("one-pair traces",21)

for N,p in [(2,2),(3,3),(4,5),(5,5),(6,7),(7,7)]:
    r = N//2
    words = [tuple(sum(c*t**j for j,c in enumerate(v))%p for t in range(N))
             for v in product(range(p),repeat=r)]
    for S in combinations(range(N),r):
        assert len({tuple(w[i] for i in S) for w in words})==len(words)
        assert len({tuple(w[i] for i in range(N) if i not in S)
                    for w in words})==len(words)
print("interpolation supports 2 through 7")

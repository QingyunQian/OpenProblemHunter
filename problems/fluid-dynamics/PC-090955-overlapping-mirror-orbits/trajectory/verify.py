"""Discrete orbit counts and an exact half-filled overlay. Standard library."""
from fractions import Fraction as F
from math import gcd
from random import Random


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mob(n):
    p, sign = 2, 1
    while p*p <= n:
        if not n % p:
            n //= p
            if not n % p:
                return 0
            sign = -sign
        p += 1
    return sign if n == 1 else -sign


def score(s):
    ds = list(s)
    c = {k: sum(mob(d//k)*s[d] for d in ds if d % k == 0) for k in ds}
    return sum(k*max(0,v) for k,v in c.items()), c


def cyclic(n, patterns):
    ds = divisors(n)
    order = [n//gcd(j,n) for j in range(n)]
    generators = {d: [i for i,t in enumerate(order) if t == d] for d in ds}
    phi = {d: len(generators[d]) for d in ds}
    w = {d: sum(F(d//j,phi[d]) for j in ds if j>1 and d%j==0 and mob(j)==1) for d in ds}
    cosets = {d: [sum(1<<x for x in range(i,n,n//d)) for i in range(n//d)] for d in ds}
    count, neg, eq = 0, 0, 0
    for b in patterns:
        count += 1
        s = {d:d*sum((m&b)==m for m in cosets[d]) for d in ds}
        h,c = score(s)
        neg += int(min(c.values())<0)
        full = sum(phi[d]*s[d] for d in ds)
        assert full == sum(k*c[k] for k in ds)
        budget = F(full)
        for d in ds:
            pairs = sum(((b << r | b >> (n-r)) & b).bit_count() for r in generators[d])
            bad = pairs - phi[d]*s[d]
            assert bad >= 0
            budget += w[d]*bad
        assert h <= budget
        if max(w.values())<1:
            assert budget <= s[1]**2
            if h == s[1]**2:
                assert not b or b in cosets[s[1]]
                eq += 1
    return count,neg,eq


def overlay():
    # Units 1/192 on the phase circle, open mirror components.
    m = 192
    radius = [9,9,6,9,6,9]
    def inside(u):
        return any(min((u-32*i)%m,(32*i-u)%m)<a for i,a in enumerate(radius))
    filled = [inside(F(2*i+1,2)) for i in range(m)]
    assert sum(filled)==96
    active = {}
    for d in range(1,m+1):
        # Project closed diffuse cells under multiplication by d.
        free = [True]*m
        for i,mirror in enumerate(filled):
            if not mirror:
                for j in range(d):
                    free[(d*i+j)%m]=False
        pivot=free.index(False)
        run,total=0,0
        for j in range(1,m+1):
            if free[(pivot+j)%m]:
                run += 1
            else:
                total += run*run
                run = 0
        if total:
            active[d]=F(total,m*m*d)
    assert list(active)==[1,2,3,6]
    h,c = score(active)
    assert c[1]<0 and h<F(1,4)
    print("orders",list(active), "c1",c[1],"H",h, "width",F(2*max(radius),m))


if __name__ == "__main__":
    rng = Random(90955)
    total = [0,0,0]
    for n in range(1,17):
        total=[x+y for x,y in zip(total,cyclic(n,range(1<<n)))]
    print("exhaustive n=1..16 (cases, negative c, ties including empty)",*total)
    print("seeded n=30",*cyclic(30,(rng.getrandbits(30) for _ in range(3000))))
    overlay()

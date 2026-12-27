"""Finite checks for the commuting rank-three inequality at the endpoint.

Uses integer interval arithmetic. Entropies and log bounds are in units of
1/M nats. Run next to verify_rank_two.py on a remote CPU with Python 3.10+.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from fractions import Fraction as Q
from verify_rank_two import check, sites, lam, q

M = 10**12
B = 3*10**6
P = tuple(int(x*B) for x in q)
check(sum(P) == B and all(Q(x,B)==y for x,y in zip(P,q)))
check(2*M*9 < 37*8*3**37)


def unit(n, d):
    # 1 <= n/d <= 2. Eighteen downward roundings, tail < 1/M.
    a, b = n-d, n+d
    check(0 <= 3*a <= b)
    lo = sum(2*M*a**j//(j*b**j) for j in range(1, 37, 2))
    return lo, lo+19


L2, U2 = unit(2, 1)


@lru_cache(None)
def logs(n, d):
    check(n > 0 and d > 0)
    s = n.bit_length()-d.bit_length()
    n <<= max(0, -s)
    d <<= max(0, s)
    if n < d:
        n *= 2
        s -= 1
    lo, hi = unit(n,d)
    return lo+min(s*L2,s*U2), hi+max(s*L2,s*U2)


def sign(i,j):
    return -1 if (i&j).bit_count()%2 else 1


def deficit(w):
    n, d = lam.numerator, lam.denominator
    a = max(w)
    v = [n**x*d**(a-x) for x in w]
    total = 0
    for j in range(len(w)):
        t = sum(sign(i,j)*x for i,x in enumerate(v))
        total += t*logs(t,d**a)[0]
    return total//(len(w)*d**a)


@lru_cache(None)
def powers(j):
    return Q(P[1],P[0])**j


@lru_cache(None)
def factor(delta):
    x = 1+sum(map(powers,delta))
    return logs(x.numerator,x.denominator)


def ambiguity(cols):
    counts = {(0,)*len(cols[0]): 1}
    for site in cols:
        nxt = Counter()
        for e, p in enumerate(P):
            jump = tuple(int(e != s)-int(e != 0) for s in site)
            for delta, mass in counts.items():
                nxt[tuple(a+b for a,b in zip(delta,jump))] += mass*p
        counts = nxt
    den = B**len(cols)
    check(sum(counts.values()) == den)
    low = high = 0
    for delta, mass in counts.items():
        a,b = factor(tuple(sorted(delta)))
        low += mass*a
        high += mass*b
    return low//den, -(-high//den)


@lru_cache(None)
def single(a):
    return ambiguity([(1,)]*a)


@lru_cache(None)
def plane(a,b,c):
    # Upper bound for each commuting rank-two section.
    upper = []
    for t in range(0,a+1,2):
        cols = sites(a,b,c,t)
        if cols is not None:
            upper.append(ambiguity(cols)[1])
    return max(upper)


A = range(1,8)
LINES = sorted({tuple(sorted((i,j,i^j))) for i in A for j in A if i!=j})


def profiles(w):
    # One site of rank two with kernel <x> consumes one unit from
    # each of the three dual characters vanishing on x.
    residual = [0]
    for g in A:
        a = -sum(sign(i,g)*w[i] for i in A)
        check(a%2==0)
        residual.append(a//2)
    dual = {x: [g for g in A if sign(g,x)==1] for x in A}
    def bit(g,i):
        return int(sign(g,i)<0)
    def recurse(x, cols):
        if x==8:
            if any(k%2 for k in residual):
                return
            cols = cols+[tuple(bit(g,i) for i in A) for g in A
                         for _ in range(residual[g]//2)]
            check(tuple(sum(z!=0 for z in row) for row in zip(*cols))==w[1:])
            yield cols
            return
        a,b,c = dual[x]
        site = tuple(bit(a,i)+2*bit(b,i) for i in A)
        for k in range(1+min(residual[g] for g in dual[x])):
            for g in dual[x]:
                residual[g] -= k
            yield from recurse(x+1, cols+[site]*k)
            for g in dual[x]:
                residual[g] += k
    yield from recurse(1,[])


def weights():
    # Greedy basis 1,2,4. The binary sum is bitwise xor.
    for a in range(2,7):
        for b in range(a,7):
            for d in range(b+a%2,a+b+1,2):
                for c in range(b,9):
                    for e in range(c+a%2,a+c+1,2):
                        for f in range(c+b%2,b+c+1,2):
                            for g in range(c,min(c+d,b+e,a+f)+1):
                                w = (0,a,b,d,c,e,f,g)
                                if any(sum(w[j] for j in line)%2 for line in LINES):
                                    continue
                                if any(sum(sign(i,j)*w[i] for i in A)>0 for j in A):
                                    continue
                                yield w


def tail():
    l, z = Q(755,1000), Q(570,1000)
    u = Q(357,1000)
    check(single(6)[1] < M*u*lam**12)
    check(Q(1,2)/(1+l**6) > Q(421,1000))
    check(Q(1,2)/(1+3*l**6) > Q(321,1000))
    check((500-357)+(421-357) > 4*(357-321))
    # If b>=7, bound the losses in both remaining cosets.
    for a in range(2,6):
        gap = Q(deficit((0,a))-single(a)[1],M)
        loss2 = max(Q(0),u-Q(1,2)/(1+l**a))
        loss3 = max(Q(0),u-Q(1,2)/(1+l**a+2*l**7))
        check(gap > (2*loss2+4*loss3)*z**7)
    # For b<=6, c>=9, combine the exact rank-two margin with a tail.
    margin = M
    for a in range(2,7):
        for b in range(a,7):
            for d in range(b+a%2,a+b+1,2):
                gap = deficit((0,a,b,d))-plane(a,b,d)
                margin = min(margin,gap)
    loss = 4*(u-Q(1,2)/(1+3*l**2))*z**9
    check(margin > loss*M)
    print("rank-two margin units",margin,"tail loss upper units",int(loss*M)+1)


def main():
    tail()
    counts = Counter()
    worst = M
    for w in weights():
        counts["total"] += 1
        z = deficit(w)
        best = sum(single(w[j])[1] for j in A)
        if best<z:
            counts["single"] += 1
        else:
            for j in A:
                upper = sum(plane(*sorted(w[i] for i in line)) for line in LINES
                            if j in line)-2*single(w[j])[0]
                best = min(best,upper)
                if best<z:
                    break
            if best<z:
                counts["planes"] += 1
            else:
                counts["exact"] += 1
                for cols in profiles(w):
                    counts["profiles"] += 1
                    gap = z-ambiguity(cols)[1]
                    check(gap>0)
                    worst = min(worst,gap)
                continue
        worst = min(worst,z-best)
    print(dict(counts),"gap lower units",worst,"units per nat",M)
    print("PASS")


if __name__ == "__main__":
    main()

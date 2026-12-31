# PC-90955 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/8581) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Compared the previous disjoint and prime-power cases and checked the charges to incomplete pairs. Repeated the finite cyclic enumeration and the mixed example.

## Session events

### 01 · 2026-12-31T07:10:22.263Z · github.search_issues

~~~text
{"query":"\"PC-90955\" OR \"PC-090955\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T07:12:43.665Z · Web search

~~~text
{"type":"search","query":"fine grating patterned tube molecular flow resonance transmission mirror arithmetic sieve overlapping prime powers","queries":null}
~~~

### 03 · 2026-12-31T07:22:56.472Z · Manuscript input

[90955_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A geometric and arithmetic condition
Let $A$ be the open mirror phase on the unit circle, a finite union of arcs of total length $0<m\le1/2$. For the physical conclusion $m=1/2$. Write $C_d$ for the subgroup of order $d$. Put
~~~

~~~text
## 2. The finite inequality
Use a cyclic group $G$ of order $M=\operatorname{lcm}(\mathcal A)$, and a subset $B\subset G$. Assume that every subgroup coset contained in $B$ has order in $\mathcal A$. All indices below divide $M$ unless specified otherwise. Write
~~~

~~~text
## 3. From cyclic sets to real intervals
For $t>0$ put $A(t)=\{x:[x,x+t]\subset A\}$ with positive orientation. In each coset $y+C_M$, $0\le y<1/M$, let $B$ consist of its members lying in $A(t)$, identified with a subset of $C_M$ by translation. A full order-$d$ coset inside $B$ certifies an interval of length $t$ in $A_d$, so (1) applies. For fixed $t$, integrating $s_d$ in $y$ gives the measure of the points from which the full forward interval of length $t$ lies in $A_d$. Thus
~~~

~~~text
## 4. Equality
If $H=m^2$, the last estimates require equal component lengths and, for every pair, a single rotation in $\mathcal R$ carrying one component exactly onto the other. After rotation the left endpoints form a subset $E\subset C_M$ containing zero. When all $w_d<1$, equality through (1) and (2) requires that almost every fiber have no incomplete pair with difference in $\mathcal R$.
~~~

~~~text
## 5. A mixed example
Use six open mirror bands centered at $i/6$ for $i=0,\ldots,5$, with respective radii $(9,9,6,9,6,9)/192$. This is half filling. The only active orders are $1,2,3,6$. To check exclusion, project an order-$d$ orbit under multiplication by six. The image must lie in an arc of length $18/32$ and has order $d/\gcd(6,d)$, so the latter is at most two. The two remaining candidates are $4,12$, and it suffices to exclude 4. A four-orbit consists of two antipodal pairs with displacement $48/192$ between them. The allowable radii for the antipodal pairs modulo half a turn are $(9,6,6)/192$ about $0,32/192,64/192$. Two distinct centers miss the required displacement by at least $16/192$, greater than any sum of their radii. The same center also fails.
~~~

### 04 · 2026-12-31T07:22:56.545Z · File input

[90955_verify.py](../trajectory/verify.py)

~~~python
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
~~~

### 05 · 2026-12-31T07:23:35.475Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
exhaustive n=1..16 (cases, negative c, ties including empty) 131070 1512 236
seeded n=30 3000 498 0
orders [1, 2, 3, 6] c1 -5/1024 H 209/1024 width 3/32
~~~

### 06 · 2026-12-31T07:25:15.972Z · Remote command

~~~text
python3 pack.py 90955
~~~

Output

~~~text
90955 problems/fluid-dynamics/PC-090955-overlapping-mirror-orbits partial result 2026-12-31T07:25:14Z
~~~

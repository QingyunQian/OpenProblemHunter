# PC-91242 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/11094) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The inspection inequality, cumulative measure ordering and secant constants were checked, with comparison to the three earlier contributions. This is a uniform all-speed window.

## Session events

### 01 · 2026-12-31T06:10:44.815Z · github.search_issues

~~~text
{"query":"\"PC-91242\" OR \"PC-091242\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:12:31.038Z · Web search

~~~text
{"type":"search","query":"Junge Lyu asymmetric ballistic annihilation uniqueness race atomless gaps fixed point velocities conditional arrival first hitting time 2026","queries":null}
~~~

### 03 · 2026-12-31T06:15:51.405Z · Manuscript input

[91242_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## Theorem
Use the half-lines and the function $F$ of PC-91242. For every $v>0$ and every atomless law of i.i.d. strictly positive gaps, the equation $p=F(p)$ has exactly one solution if
~~~

~~~text
## 1. Spatial measures
Products below are convolutions on $[0,\infty)$, and scalars stand for masses at zero. Write $g,f$ for the laws of $X,Y$ restricted to finite values. Let $H,K$ be the measures of $X+Y$ on finite races won by the right mover ($vX<Y$) and left mover ($vX>Y$), respectively. Independence of the halves and absence of ties give $H+K=gf$. Let $W$ measure the distance from the boundary to the initial position of the partner when the first particle on the positive half-line is a right mover colliding head-on with a left mover.
~~~

~~~text
## 2. A stopped inspection bound
Work at one root. Let $S_j$ be the sum of the first $j$ gaps in the half-line used for $X$, with $S_0=0$. Define a positive measure
~~~

~~~text
## 3. Between two hypothetical roots
Suppose $p_1<p_2$ are roots and put $\Delta=p_2-p_1$. Use subscripts for the corresponding laws. To test $X>t$, inspect pairs of gaps and velocities until
~~~

~~~text
## 4. The minority arrival law cannot change enough
Use $\|M\|=\sup_J |M(J)|$ over intervals, including all endpoint conventions and unbounded intervals. Convolution with a positive measure costs at most its total mass. Put $N=\|f_1-f_2\|$ and $G=\|g_1-g_2\|$. Subtracting cumulative values gives $G\le10\Delta$. For a fixed $X$ the conditions $X+Y\in J$, $vX<Y$ cut out an interval in $Y$, and likewise with $Y$ fixed. Subtracting the product measures one factor at a time therefore yields
~~~

~~~text
## Check
The accompanying exact enumeration uses gaps 1 and 2 with equal weights and speeds $+1,0,-17/19$. No tie is possible in the tested degrees since total length is at most 12. The program constructs collisions directly by sorting pair meeting times, then compares both distance-marked identities (2) coefficient by coefficient. This discrete finite check tests the algebra and the marking convention only. The infinite-system proof above uses the stated atomless hypotheses.
~~~

### 04 · 2026-12-31T06:15:51.537Z · File input

[91242_verify.py](../trajectory/verify.py)

~~~python
"""Finite independent regression for distance-marked prefix identities.
N=6 and gaps 1,2 keep the 17:19 race strictly tie-free.
A coefficient (n,d) uses the implicit denominator 36**n.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter

N = 6
labels = list(product([1, 2], [19, 0, -17]))
weights = {19: 9, 0: 8, -17: 1}  # per gap
f, g, W = Counter(), Counter(), Counter()
total = 0
for n in range(1, N+1):
    for word in product(labels, repeat=n):
        total += 1
        x, v, w, d = [], [], 1, 0
        for gap, speed in word:
            d += gap
            x.append(d)
            v.append(speed)
            w *= weights[speed]
        # Times have common denominator 19*17*36.
        events = sorted(((x[j]-x[i])*(19*17*36//(v[i]-v[j])), i, j)
                        for j in range(n) for i in range(j) if v[i] > v[j])
        alive = set(range(n))
        for _, i, j in events:
            if i in alive and j in alive:
                alive.difference_update((i, j))
                if i == 0 and j == n-1 and v[i] == 19 and v[j] == -17:
                    W[n, d] += w
        if alive == {n-1} and v[-1] == -17:
            f[n, d] += w
        # The opposite boundary gap is assigned to the right end.
        # Reordering the iid gaps leaves their total and weight unchanged.
        if alive == {0} and v[0] == 19:
            g[n, d] += w


def combine(*terms):
    out = Counter()
    for scale, term in terms:
        for key, val in term.items():
            out[key] += scale*val
    return {key: val for key, val in out.items() if val}


def mul(A, B, sign=0):
    out = Counter()
    for (n, x), a in A.items():
        for (m, y), b in B.items():
            if n+m <= N:
                assert sign == 0 or 17*x != 19*y
                if sign == 0 or sign*(17*x-19*y) > 0:
                    out[n+m, x+y] += a*b
    return dict(out)


H, K = mul(g, f, -1), mul(g, f, 1)
unit = {(0, 0): 1}
gap = {(1, 1): 1, (1, 2): 1}
for hits, race, wt in [(f, H, 1), (g, K, 9)]:
    core = combine((wt, unit), (8, mul(hits, hits)), (8, race))
    assert hits == combine((1, mul(gap, core)), (1, mul(W, hits)))
    assert W == mul(gap, mul(hits, combine((10-wt, unit), (-8, race))))
assert combine((1, H), (1, K)) == mul(g, f)
print("prefixes", total, "nonzero (degree,distance) coefficients f,g,W,H,K",
      *(len(c) for c in [f, g, W, H, K]))
print("both first-hit equations, both insertion identities and race split OK")
e, s = Q(1, 10), Q(1, 8)
p0 = (1-2*e)/(2*(1-e))
assert p0 == Q(4, 9) and 1/(2*p0)-1 == s
D = 2*(1+s)/(1-5*s+2*s*s)
c = p0*(1-p0)
assert D < 6 and 6/c < 25
low = 2*(1-s*s)-(1+s*s)*(1+s)
high = (1+s*s)*(s+5*s)
assert low > high
print("D upper", D, "squared CDF constant below", 6/c)
print("incompatible inequalities", low, ">", high, "margin", low-high)
~~~

### 05 · 2026-12-31T06:15:59.894Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
prefixes 55986 nonzero (degree,distance) coefficients f,g,W,H,K 12 12 15 15 13
both first-hit equations, both insertion identities and race split OK
D upper 72/13 squared CDF constant below 243/10
incompatible inequalities 423/512 > 195/256 margin 33/512
~~~

### 06 · 2026-12-31T06:16:22.909Z · Remote command

~~~text
python3 pack.py 91242
~~~

Output

~~~text
91242 problems/statistical/PC-091242-all-speeds-stopped-arrivals partial result 2026-12-31T06:16:22Z
~~~

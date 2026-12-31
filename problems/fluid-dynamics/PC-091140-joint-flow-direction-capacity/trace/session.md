# PC-91140 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/10093) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the joint primitive bounds, triangular capacity allocation, gradient margins and strict improvement over the earlier slip-contrast bounds. Repeated the exact-flow tests.

## Session events

### 01 · 2026-12-31T07:10:17.301Z · github.search_issues

~~~text
{"query":"\"PC-91140\" OR \"PC-091140\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T07:12:24.725Z · Web search

~~~text
{"type":"search","query":null,"queries":["ice thickness direction basal slip inverse problem near zero friction streamline sharp constant","site:github.com \"PC-91140\" slip contrast pressure ice"]}
~~~

### 03 · 2026-12-31T07:12:40.503Z · Manuscript input

[91140_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Bounds and a class with an exact answer
Use $h=\epsilon^{1/4}$, direction tolerance $\kappa h^3$, and denote the two unrestricted limits in PC-91140 by $C_-,C_+$. The errors are pairwise as in the question. For $0<k\le 11/25$, $p\ge1/2$ sufficiently close to $1/2$, put
~~~

~~~text
## 2. The joint upper test
Take a sequence whose normalized peak tends to $D>0$, with the first thickness larger there. Use the compactness and local reduction of Ma §§1–2, based on [Zhang and Cui, §§5–8](https://github.com/DelicateNorman/ice-direction/blob/cdfad75f31c0d0484c7a2b1f292e633287f03ea2/proof.md). Denote the limiting peak downstream position by $X$, the peak values by subscript $o$, and use
~~~

~~~text
## 3. The central outlet maximizes the joint test for the sine family
For the stated limiting slope, $p$ is constant,
~~~

~~~text
## 4. The capacity problem and exact allocation
Take $D$ strictly below the endpoint of (1). We will produce smooth fast-phase potentials $U(x,z)$, periodic in $z$ with period $8D$, satisfying
~~~

~~~text
## 5. Lifting the allocation to admissible ice fields
We detail how to adapt Ma §§4–5 to (5). First take $p>1/2$ close to $1/2$. Use the zero-slip background
~~~

~~~text
## 6. Strict improvements
Ma's earlier sufficient condition (6) at $k=2/5$ is
~~~

### 04 · 2026-12-31T07:12:40.571Z · File input

[91140_verify.py](../trajectory/verify.py)

~~~python
"""Checks of the shape capacity test and the streamline bounds."""
from fractions import Fraction as Q
from math import exp,pi,sinh,sqrt
from itertools import combinations

def primitive(z,D):
    return D*D*z*z/2 - D*z**3/12

for i in range(1,8):
    D=Q(i,4)
    for j in range(1,101):
        u=Q(j,100)
        lo,hi=2*D*(1-u),2*D*(1+u)
        assert (primitive(hi,D)-primitive(lo,D))/(hi-lo)==D**3*(1-u*u/3)
        assert 3*u-u**3<=2
print("centered mean and triangular capacity checks",700)

# Three groups with normalized rates and budgets on eight equal durations.
# Check all cut inequalities against an independent augmenting-path solution.
def feasible(dem,rate,cap):
    n,m=len(dem),len(rate)
    t=n+m+1
    a=[[0]*(t+1) for _ in range(t+1)]
    for i,w in enumerate(dem):
        a[0][i+1]=w
        for j,r in enumerate(rate):
            a[i+1][n+j+1]=r
    for j,c in enumerate(cap):
        a[n+j+1][t]=c
    while True:
        prev={0:None}
        queue=[0]
        for v in queue:
            for u,c in enumerate(a[v]):
                if c>0 and u not in prev:
                    prev[u]=v
                    queue.append(u)
        if t not in prev: return sum(a[0])==0
        path=[]
        w=t
        while w:
            path.append((prev[w],w))
            w=prev[w]
        b=min(a[v][u] for v,u in path)
        for v,u in path:
            a[v][u]-=b
            a[u][v]+=b

tests=passed=0
for c1 in range(1,10):
    for c2 in range(1,10):
        for c3 in range(1,10):
            dem=[2,4,5,6,6,5,4,2]
            rate=[1,3,4]
            cap=[c1,2*c2,3*c3]
            ok=all(sum(sorted(dem,reverse=True)[:k])<=sum(min(k*r,c) for r,c in zip(rate,cap)) for k in range(1,9))
            assert feasible(dem,rate,cap)==ok
            passed+=int(ok)
            tests+=1
assert 0<passed<tests
print("capacity versus exact flow",tests,"feasible",passed)

k=0.44
grad=1.68/5*sqrt(k*k+(2*pi*sinh(k)+k*k/(2*pi))**2)
assert grad<0.99
assert exp(3.2)<25 and 0.75**0.6<0.85 and exp(2)*sqrt(0.75)>6.3
upper=1.5*(25*0.85*1.25/4)/1.7
assert upper<5.9
print("reference gradient bound %.7f, crossover direction factor below 5.9, maximum expansion above 6.3"%grad)
~~~

### 05 · 2026-12-31T07:12:46.428Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
centered mean and triangular capacity checks 700
capacity versus exact flow 729 feasible 268
reference gradient bound 0.9807304, crossover direction factor below 5.9, maximum expansion above 6.3
~~~

### 06 · 2026-12-31T07:13:16.204Z · Remote command

~~~text
python3 pack.py 91140
~~~

Output

~~~text
91140 problems/fluid-dynamics/PC-091140-joint-flow-direction-capacity partial result 2026-12-31T07:13:07Z
~~~

# PC-8122 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008122/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The original construction and checks are in the linked timeline and manuscript. The second review compared the niceness definition with the paper, checked the exact distance identity and the compactness argument for both short and long chords, and reran the rational examples.

## Session events

### 01 · 2026-12-31T08:09:11.744Z · github.search_issues

~~~text
{"query":"\"PC-8122\" OR \"PC-008122\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:09:12.790Z · Web search

~~~text
{"type":"search","query":null,"queries":["\"wire billiards\" nice closed curve Ivrii conjecture counterexample four periodic open set preprint 2026","\"nice wires\" periodic orbits wire billiard map Bialy reflectivity"]}
~~~

### 03 · 2026-12-31T08:09:58.817Z · Manuscript input

[8122_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Four arcs with a prescribed chord length
Take a small $R>0$. In a fixed oriented plane let $e_i$ be the four successive unit coordinate directions at angles $i\pi/2$, indices modulo four. Complete the plane by three orthonormal directions $z,p_0,p_1$ and put $p_{i+2}=p_i$. Set
~~~

~~~text
## 2. Closing the wire
Use the unit circle of angular parameter $\theta$, with local coordinate $s=\sin(\theta-i\pi/2)$ near each quarter point. In fixed disjoint small neighborhoods add $R p_i$ times a fixed smooth bump equal to one in a smaller neighborhood. Call the result $B$. Its difference from the circle is $O(R)$ in $C^2$. On $|s|\le R$ in the $i$-th chart,
~~~

~~~text
## 3. The global twist
For every chord write $P$ for orthogonal projection perpendicular to that chord. We show
~~~

~~~text
## 4. Area
Writing $\sigma$ for starting arclength, the identity $\cos\alpha=-L_1/|X_i'(s)|$ gives
~~~

### 04 · 2026-12-31T08:09:58.878Z · File input

[8122_verify.py](../trajectory/verify.py)

~~~python
"""Exact checks of the four consecutive arc charts and twist recurrence."""
from fractions import Fraction as F

def add(*ps):
    ans={}
    for p in ps:
        for k,v in p.items(): ans[k]=ans.get(k,0)+v
    return {k:v for k,v in ans.items() if v}

def mul(p,q):
    return add(*[{(i+k,j+m):v*w} for (i,j),v in p.items()
                for (k,m),w in q.items()])

def const(x): return {(0,0):F(x)}
def scale(x,p): return mul(const(x),p)
def sq(p): return mul(p,p)

s,t={(1,0):1},{(0,1):1}
for q,p in [(7,10),(41,58),(239,338),(1393,1970)]:
    R,C=F(1,q),F(p,q)
    assert C*C==2+2*R*R
    l=1/C
    a=l**3
    u=-l*a
    def x(y): return add(const(1),scale(u,sq(y)))
    def v2(y):
        return add(const(R**2),scale(l*l-1-2*u,sq(y)),scale(-u*u-a*a/2,sq(sq(y))))
    d2=add(sq(add(x(s),t)),sq(add(s,scale(-1,x(t)))),
           scale(a*a/2,sq(add(sq(s),sq(t)))),v2(s),v2(t))
    L=add(const(C),scale(l,t),scale(-l,s),scale(a,mul(s,t)))
    assert d2==sq(L)
    assert C-2*l*R-a*R*R>0
    vpp=(l*l-1-2*u)/R
    assert -2*R<=vpp<0 and 1+vpp*R-(u*u+a*a/2)*R*R>0
    print("q",q,"identity OK, 2u, z''^2, v'':",*(round(float(h),8) for h in (2*u,2*a*a,vpp)))
    for i in range(-4,5):
        for j in range(-4,5):
            x0,y0=R*i/5,R*j/5
            x1,y1=x0,y0
            for k in range(4):
                h=-x1
                assert l+a*x1+(-l+a*h)==0
                x1,y1=y1,h
            assert (x1,y1)==(x0,y0)
for b in (F(0),F(1)):
    for c in (F(0),F(1)):
        assert (1-b/2)*(1-c/2)+b*c/4>=F(1,4)
print("Four-step recurrence and limiting cone endpoint products OK")
~~~

### 05 · 2026-12-31T08:10:07.464Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
q 7 identity OK, 2u, z''^2, v'': -0.4802 0.235298 -0.2086
q 41 identity OK, 2u, z''^2, v'': -0.49940565 0.24955437 -0.03655637
q 239 identity OK, 2u, z''^2, v'': -0.49998249 0.24998687 -0.006276
q 1393 identity OK, 2u, z''^2, v'': -0.49999948 0.24999961 -0.00107681
Four-step recurrence and limiting cone endpoint products OK
~~~

### 06 · 2026-12-31T08:10:37.125Z · Remote command

~~~text
python3 pack.py 8122
~~~

Output

~~~text
8122 problems/nonlinear-dynamics/PC-008122-nice-wire-four-cycles full solution 2026-12-31T08:10:36Z
~~~

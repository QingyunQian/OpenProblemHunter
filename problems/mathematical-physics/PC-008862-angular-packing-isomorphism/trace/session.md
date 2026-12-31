# PC-8862 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008862/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

Compared the question at a given metric with prior typical-surface results. Checked the finite joining construction, the nonconstant time ratio and disjoint images under right coset representatives. Tested the Jacobian and central fundamental cells.

## Session events

### 01 · 2026-12-31T08:04:39.615Z · Web search

~~~text
{"type":"search","query":null,"queries":["\"translation\" \"isomorphic\" flows distinct directions 2026 Chaika disjoint translation surfaces directional rigidity angles","\"Hausdorff\" pairs directions weak mixing disjoint fixed translation surface singular spectrum rotations"]}
~~~

### 02 · 2026-12-31T08:09:16.858Z · github.search_issues

~~~text
{"query":"\"PC-8862\" OR \"PC-008862\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T08:10:51.020Z · Web search

~~~text
{"type":"search","query":null,"queries":["self similarity group flows translation surfaces typical directions full measure isomorphism rigid directional scaling Fraczek","Chaika directional flows fixed surface any translation surface \"isomorphism\" 2026 positive measure directions torus covers"]}
~~~

### 04 · 2026-12-31T08:13:15.463Z · Web search

~~~text
{"type":"search","query":"translation surfaces nonlattice Veech group first kind conservative angular action divergent type translation surfaces lattice normal subgroup nonlattice infinite affine Veech examples","queries":null}
~~~

### 05 · 2026-12-31T08:32:05.339Z · File input

[8862_verify.py](../trajectory/verify.py)

~~~python
"""Tests of the angular packing bounds and time-change cocycle."""
import sympy as s
from fractions import Fraction as F
from itertools import product
x,a,b,c,d=s.symbols('x a b c d',real=True)
y=(c+d*x)/(a+b*x)
jac=s.cancel(s.diff(y,x)*(1+x*x)/(1+y*y))
assert s.cancel(jac*((a+b*x)**2+(c+d*x)**2)-(a*d-b*c)*(1+x*x))==0
def mv(A,x):
    return (A[0]*x[0]+A[1]*x[1],A[2]*x[0]+A[3]*x[1])
def q(x): return sum(t*t for t in x)
def ratio(A,x): return F(q(mv(A,x)),q(x))
mats=[(2,1,1,1),(1,3,0,1),(0,-1,1,0),(F(3,2),0,0,F(2,3))]
for A,B,k in product(mats,mats,range(-40,41)):
    v=(53,k)
    assert ratio(A,mv(B,v))*ratio(B,v)==F(q(mv(A,mv(B,v))),q(v))
print("Jacobian and clock cocycle verified")
for u in (F(1,10),F(3,2),F(4)):
    for k,j in product(range(-50,51),range(-5,6)):
        t=u*k/100
        assert 1/(1+t*t)>=1/(1+(t+j*u)**2)
for r in (F(5,4),F(3,2),F(5)):
    assert s.simplify(s.sin(2*s.atan(s.Rational(r))-s.pi/2)-(s.Rational(r)**2-1)/(s.Rational(r)**2+1))==0
    for k,j in product(range(101),range(-5,6)):
        t=1/r+(r-1/r)*k/100
        T=t*r**(2*j)
        assert t/(1+t*t)>=T/(1+T*T)
print("Parabolic and hyperbolic maximal-weight cell tests passed")
~~~

### 06 · 2026-12-31T08:32:25.403Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Jacobian and clock cocycle verified
Parabolic and hyperbolic maximal-weight cell tests passed
~~~

### 07 · 2026-12-31T08:32:26.751Z · github.search_issues

~~~text
{"query":"\"PC-8862\" OR \"PC-008862\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 08 · 2026-12-31T08:34:15.333Z · Web search

~~~text
{"type":"search","query":null,"queries":["isomorphism direction flows translation surfaces Chaika 2026 positive measure isomorphic symmetry affine self-correspondence","directional flows typical isomorphism classes quasi-similarity disjointness exceptional Veech groups 2026"]}
~~~

### 09 · 2026-12-31T08:37:54.878Z · Manuscript input

[8862_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## Scope
Use the original Euclidean metric on the specified surface $X$, not a typical deformation of it. Directions are **oriented** unit vectors $v$ with normalized angular measure $m$. Write $T_v^t$ for translation by time $t$. The following bounds hold even for
~~~

~~~text
## A finite joining forces a singular overlap
A fact used below is that almost every directional flow $U$ has graph probabilities along a sequence $t_j\to\infty$ converging weakly to a self-joining which dominates $\gamma>0$ times the diagonal. Here is a proof to specify the exceptional directions. By directional unique ergodicity [3] and exclusion of the countably many saddle-connection and periodic directions, take an ergodic aperiodic direction. Shrink perpendicular intervals about a regular point with complete orbit. First return to each interval is by translation on at most $b$ pieces with constant times, where $b$ depends only on the cone data. Indeed recurrence gives return almost everywhere by a flow box. Cut at first backward hits of the interval by incoming singular rays and the two endpoint rays. Interior regular returns extend to strips of constant time by parallel transport. A boundary of such a strip would have to encounter a cone or an endpoint at or before return, since an earlier transversal interior intersection would persist on the strip. This gives the bound, also for subintervals.
~~~

~~~text
## Why a varying relative speed causes exclusion
Choose a finite positive measure $\tau$ dominating the singular parts of centered maximal spectral types for all the ergodic flows on the list. Use a summable positive combination of the normalized singular parts, omitting zero terms. It is singular and $\tau(\{0\})=0$. With $D_r(\xi)=r\xi$, we have
~~~

~~~text
## Explicit bounds with only one generator
Suppose a derivative in orthonormal coordinates is a shear $(x,y)\mapsto(x+s y,y)$, $s\ne0$. On each semicircle parametrized by $t=x/y$ with sign of $y$ fixed it translates $t$ by $s$. Conditional angular density is $1/(\pi(1+t^2))$. All nontrivial powers are nonconformal. Almost every orbit of this translation has at most one selected point by (1), using countably many null exclusions and parametrizing the orbits by a fundamental interval. Its maximal weight is at the representative nearest zero. Integrating over $[-|s|/2,|s|/2)$ gives
~~~

### 10 · 2026-12-31T08:38:10.643Z · Remote command

~~~text
python3 pack.py 8862
~~~

Output

~~~text
8862 problems/mathematical-physics/PC-008862-angular-packing-isomorphism partial result 2026-12-31T08:38:09Z
~~~

# PC-5822 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005822/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the two independent convex interpolation steps and the optimizing exceptional-set split. Repeated the polynomial and power identities.

## Session events

### 01 · 2026-12-31T08:16:17.922Z · github.search_issues

~~~text
{"query":"\"PC-5822\" OR \"PC-005822\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:16:27.987Z · Web search

~~~text
{"type":"search","query":null,"queries":["A shape-independent improvement for two arbitrary convex frequency bands two convex","5822 Volume-only exponent in the multidimensional Nazarov uncertainty inequality  arXiv 2026"]}
~~~

### 03 · 2026-12-31T08:23:20.268Z · Manuscript input

[5822_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Result and normalization
Suppose $\Sigma$ is the union of two convex bodies in $\mathbb R^d$, $d\ge2$. The other set $S$ is arbitrary of finite measure. By Fourier symmetry one can reverse the roles. Write $V=|S||\Sigma|$, $L=\max(1,V^{1/d})$. I obtain
~~~

~~~text
## 2. Interpolation estimates
On a box in $k$ variables a sum of at most two polynomials of degree $<m$, each modulated by an arbitrary real frequency, is bounded in supremum by $e^{C_d m}$ times its supremum on any Borel subset of relative measure at least $1/2$. Indeed, after affine normalization to a cube, polar integration about any target point gives a ray with visible length at least $c_d$ within distance $\sqrt k$ (bound the polar Jacobian from above). Use the one-dimensional exponential-polynomial estimate of Kovrizhkin, Lemma 3, in the sup norm along that ray. The other coordinates, if fixed, play no role.
~~~

~~~text
## 3. Crossed coordinates for large distortion
Assume $R>1$, so $a,b\ge1$. Now take
~~~

~~~text
## 4. Costs
For either estimate,
~~~

### 04 · 2026-12-31T08:23:20.352Z · File input

[5822_verify.py](../trajectory/verify.py)

~~~python
"""Exact checks for the interpolation residual and cost balance."""
from fractions import Fraction as F
from math import prod, factorial

for m in range(2,25):
    nodes=list(range(1,m+1))
    weights=[prod(F(-z,j-z) for z in nodes if j!=z) for j in nodes]
    assert sum(map(abs,weights))==2**m-1
    for degree in range(m):
        assert sum(w*z**degree for w,z in zip(weights,nodes))==int(degree==0)
    def f(x,y):
        return (x+3)**(m-1)*(1+y**(2*m))+(x**(2*m)+1)*(y-1)**(m-1)
    def h(y):
        return f(0,y)-sum(w*f(z,y) for w,z in zip(weights,nodes))
    for y in range(2*m+1):
        assert h(y)==h(2)*(y-1)**(m-1)
    assert F(1,8)+m*F(1,8*m)==F(1,4)
print("Lagrange exactness and crossed residual, m=2..24, OK")
for d in range(2,33):
    r=F(d,2*d-1)
    assert 1+r/d==(d-r)/(d-1)==F(2*d,2*d-1)
    for k in range(201):
        rho=F(k,50)
        t=max(F(1),(d-rho)/(d-1))
        assert d*t>=d and (d-1)*t>=d-rho
        assert min(1+rho/d,t)<=F(2*d,2*d-1)
        if rho>=1:
            assert t==1
    if d<=6:
        print("dimension",d,"transition power of L",r,"uniform power of V",F(2,2*d-1))
print("Exceptional-set powers and balancing, d=2..32, OK")
~~~

### 05 · 2026-12-31T08:23:43.915Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Lagrange exactness and crossed residual, m=2..24, OK
dimension 2 transition power of L 2/3 uniform power of V 2/3
dimension 3 transition power of L 3/5 uniform power of V 2/5
dimension 4 transition power of L 4/7 uniform power of V 2/7
dimension 5 transition power of L 5/9 uniform power of V 2/9
dimension 6 transition power of L 6/11 uniform power of V 2/11
Exceptional-set powers and balancing, d=2..32, OK
~~~

### 06 · 2026-12-31T08:24:23.002Z · Remote command

~~~text
python3 pack.py 5822
~~~

Output

~~~text
5822 problems/mathematical-physics/PC-005822-two-convex-bands partial result 2026-12-31T08:24:21Z
~~~

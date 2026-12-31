# PC-6448 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006448/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the two normals, conformal rescaling, corner inequality and cancellation of the auxiliary endpoint. Repeated the spherical harmonic checks.

## Session events

### 01 · 2026-12-31T08:30:40.500Z · github.search_issues

~~~text
{"query":"\"PC-6448\" OR \"PC-006448\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:30:46.584Z · Web search

~~~text
{"type":"search","query":"Bartnik inner mass small mean curvature general perturbations second variation nearly round Penrose inequality","queries":null}
~~~

### 03 · 2026-12-31T08:32:58.328Z · Manuscript input

[6448_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Expansion
Write $A_*$ for the supremum of least separating areas, so the entropy is $A_* /(4G\hbar)$. For the two-sided statement use smooth compact fill-ins with minimal inner boundary, allowing disconnected horizons. One may also include fill-ins with other ends for which a smooth compact least separator exists, bounding a compact region with the prescribed sphere. Empty interiors count as zero when there is no inner end or horizon.
~~~

~~~text
## 2. Inner collar for fixed nonspherical data
More generally impose $R_g\ge-6\kappa$ with $\kappa=0$ or $L^{-2}$. Fix any smooth sphere metric $\gamma$ for which $J=-\Delta_\gamma+K_\gamma+3\kappa$ has positive first eigenvalue. Then $f=J^{-1}h>0$, by the maximum principle after division by a positive first eigenfunction. I claim
~~~

~~~text
## 3. Auxiliary outer collar
For the matching upper bound choose $c>\max h$ and put
~~~

~~~text
## 4. Universal upper comparison in the indicated class
Cut any competing fill-in at its least separating surface. In the compact minimal-boundary case such a surface exists by area minimization among separating boundaries, with the strictly mean-convex outer sphere as a barrier. In dimension three the minimizing boundary is smooth, and contact with a minimal boundary component allows that component itself by the maximum principle. Discard the far side. Glue on the auxiliary exterior, regardless of the original exterior used to specify the data.
~~~

### 04 · 2026-12-31T08:32:58.414Z · File input

[6448_verify.py](../trajectory/verify.py)

~~~python
"""Exact angular checks. Coefficients in the Legendre basis on a round sphere."""
from fractions import Fraction as F
def inner(h,g):
    return sum(x*y/F(2*j+1) for j,(x,y) in enumerate(zip(h,g)))
def inverse(h,r):
    return [x*r*r/F(1+j*(j+1)) for j,x in enumerate(h)]
for r in (F(1),F(3,2),F(7,3)):
    for degree in (0,1,2,6,20):
        h=[F(1)]+[F((-1)**j,4*2**j) for j in range(1,degree+1)]
        assert sum(map(abs,h[1:]))<1
        loss=inner(h,inverse(h,r))/2
        for c in (2,5,11):
            k=[F(c)]+[0]*degree
            f=inverse([a-b for a,b in zip(k,h)],r)
            outer=inner([a+b for a,b in zip(k,h)],f)/2-r*r*c*c/2
            assert -outer==loss
        if degree==0:
            assert loss==r*r/2
        if degree<4:
            print("radius",r,"degree",degree,"fractional area loss coefficient",loss)
print("45 outer collar checks including constant-data Schwarzschild limit OK")
~~~

### 05 · 2026-12-31T08:33:09.352Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
radius 1 degree 0 fractional area loss coefficient 1/2
radius 1 degree 1 fractional area loss coefficient 577/1152
radius 1 degree 2 fractional area loss coefficient 80789/161280
radius 3/2 degree 0 fractional area loss coefficient 9/8
radius 3/2 degree 1 fractional area loss coefficient 577/512
radius 3/2 degree 2 fractional area loss coefficient 80789/71680
radius 7/3 degree 0 fractional area loss coefficient 49/18
radius 7/3 degree 1 fractional area loss coefficient 28273/10368
radius 7/3 degree 2 fractional area loss coefficient 565523/207360
45 outer collar checks including constant-data Schwarzschild limit OK
~~~

### 06 · 2026-12-31T08:33:30.392Z · Remote command

~~~text
python3 pack.py 6448
~~~

Output

~~~text
6448 problems/gravitation/PC-006448-outer-entropy-second-variation partial result 2026-12-31T08:33:29Z
~~~

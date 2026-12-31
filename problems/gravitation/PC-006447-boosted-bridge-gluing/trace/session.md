# PC-6447 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006447/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked boost sign, the annular charge gap and hypotheses (1.15)–(1.19) of the gluing theorem. Repeated the numerical boost and decay checks.

## Session events

### 01 · 2026-12-31T08:36:57.235Z · github.search_issues

~~~text
{"query":"\"PC-6447\" OR \"PC-006447\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:37:08.446Z · Web search

~~~text
{"type":"search","query":"Bartnik quasi-local mass asymptotic ADM momentum MOT gluing invariant mass asymptotic outer entropy","queries":null}
~~~

### 03 · 2026-12-31T08:50:40.451Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2308.13031","pattern":"Theorem 1.7"}
~~~

### 04 · 2026-12-31T08:52:20.527Z · Manuscript input

[6447_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Lower comparison
Assume the chosen smooth end is vacuum outside a compact set, with
~~~

~~~text
## 2. A tilted two-ended bridge
Take the $t=0$ Schwarzschild bridge of mass $\mu\in[m/2,m]$. On the selected end in isotropic coordinates $y$, $s=|y|$, use
~~~

~~~text
## 3. Gluing with a vanishing gap
Use Mao–Oh–Tao Theorem 1.7 at scale $r$, dyadic, with $R/256<r\le R/128$ (allow equality at either endpoint). In coordinates $X=x/r$, use tensors $g(rX),rK(rX)$. The inner annulus $1<|X|<2$ is taken from the tilted bridge and the outer annulus $32<|X|<64$ from the prescribed end. Set
~~~

~~~text
## 4. No loss of separating area
The throat is a round sphere of radius $2\mu$. Project to a sphere of that radius by the direction $y/|y|$ on the bridge, including the opposite end. On the unmodified bridge the areal radius $\psi^2 s$ is at least $2\mu$, so this map is length nonincreasing. Throughout the tilt its differential norm is at most $2\mu/(s\sqrt{1-b^2})$, less than one by starting the tilt sufficiently far out, uniformly in $\mu$.
~~~

### 05 · 2026-12-31T08:52:20.595Z · File input

[6447_verify.py](../trajectory/verify.py)

~~~python
"""Boost, area projection and dyadic scale checks, standard library."""
from fractions import Fraction as F
from math import sqrt
for v in [0,.3,.6,.8,.95]:
    g=1/sqrt(1-v*v)
    D=[g*g,1,1]
    C=[2*t-1 for t in D]
    assert max(abs((sum(C)-t)*d-2*g*g) for t,d in zip(C,D))<1e-12
    assert abs(C[0]-4*D[0]-(sum(C)-4*D[0])+2)<1e-12
    N=50000
    avg=sum((1+(g*g-1)*((j+.5)/N)**2)**(-1.5) for j in range(N))/N
    e=g*g*avg
    p=-v*e
    assert abs(e*e-p*p-1)<1e-8
    print("v, E/m, P/m, invariant squared ratio","%.3g %.9f %.9f %.10f"%(v,e,p,e*e-p*p))
for a in [F(3,5),F(3,4),F(9,10),F(1)]:
    assert 1-2*a<0 and 2-2*a>=0
    assert (1-2*a)-1==(2-2*a)-2==-2*a
    print("decay",a,"gap power",1-2*a,"log factor",a==1)
~~~

### 06 · 2026-12-31T08:52:37.589Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
v, E/m, P/m, invariant squared ratio 0 1.000000000 0.000000000 1.0000000000
v, E/m, P/m, invariant squared ratio 0.3 1.048284837 -0.314485451 1.0000000000
v, E/m, P/m, invariant squared ratio 0.6 1.250000000 -0.750000000 1.0000000000
v, E/m, P/m, invariant squared ratio 0.8 1.666666667 -1.333333333 1.0000000000
v, E/m, P/m, invariant squared ratio 0.95 3.202563076 -3.042434922 1.0000000000
decay 3/5 gap power -1/5 log factor False
decay 3/4 gap power -1/2 log factor False
decay 9/10 gap power -4/5 log factor False
decay 1 gap power -1 log factor True
~~~

### 07 · 2026-12-31T08:53:01.316Z · Remote command

~~~text
python3 pack.py 6447
~~~

Output

~~~text
6447 problems/gravitation/PC-006447-boosted-bridge-gluing partial result 2026-12-31T08:53:00Z
~~~

### 08 · 2026-12-31T08:55:19.157Z · github.search_issues

~~~text
{"query":"\"PC-6447\" OR \"PC-006447\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

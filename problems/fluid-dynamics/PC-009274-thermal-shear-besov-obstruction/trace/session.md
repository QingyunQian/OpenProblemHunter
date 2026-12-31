# PC-9274 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009274/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the thermal covariance power, short initial entropy bound and order of the fixed-amplitude and mixture limits. Repeated the contraction and increment tests.

## Session events

### 01 · 2026-12-31T08:36:57.056Z · github.search_issues

~~~text
{"query":"\"PC-9274\" OR \"PC-009274\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:37:05.866Z · Web search

~~~text
{"type":"search","query":"thermal stochastic navier stokes cutoff relative entropy initial data structure functions Besov regularity","queries":null}
~~~

### 03 · 2026-12-31T08:47:27.335Z · Manuscript input

[9274_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The law and the force
Normalize torus volume to one. Take $T=1$, $f=(\sin y,0,0)$, and initial data
~~~

~~~text
## 2. Fluctuation estimate
Write $P$ for the solenoidal mean-zero Fourier cutoff in the question, $H=-\Delta$ on its real range, $n$ for the real dimension, $B(v,w)=P(v\cdot\nabla w)$ and $b=Pu_A$. In orthonormal velocity coordinates the noise covariance per unit time is $2\nu\theta H$ with $\theta=C\nu^{11/4}$ for a positive fixed normalization $C$. In fact contraction of the symmetric traceless stress covariance with $k$ twice gives a scalar multiple of $|k|^2 I$ plus a longitudinal term killed by the Leray projection. Thus
~~~

~~~text
## 3. Starting at the point mass
Set $t_0=\nu^8$. Itô's formula, the radial bound and $\nu\theta\operatorname{tr}H=O(1)$ give $\mathbb E|e(t)|^2\le C_A t$ and $\sup_{t\le1}\mathbb E|e(t)|^4\le C_A$, since $e(0)=0$. For the latter estimate the additional quadratic variation terms are bounded by a constant times $|e|^2$.
~~~

~~~text
## 4. Divergence of every proposed bound
Take a spatial shift by $h=1/A$ in the $y$ direction. For (1) the squared $L^2$ increment of the last component divided by $A^2$ is
~~~

### 04 · 2026-12-31T08:47:27.400Z · File input

[9274_verify.py](../trajectory/verify.py)

~~~python
"""Scaling and shear checks for the fixed-law example."""
from fractions import Fraction as Q
from math import pi,sin,cos
alpha=Q(3,4)
temp=2*Q(15,8)-1
exponents=(temp-3*alpha,1+temp-5*alpha,8-5*alpha-1)
assert exponents==(Q(1,2),0,Q(13,4))
print("temperature, n*temperature, injection, start-cost powers",temp,*exponents)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
for k in ((1,2,3),(1,0,0),(0,1,-3)):
    x,y,z=k
    for p in ((-y,x,0),(z,0,-x)):
        assert dot(k,p)==0
        value=0
        for i in range(3):
            for j in range(3):
                for l in range(3):
                    for m in range(3):
                        S=(i==l)*(j==m)+(i==m)*(j==l)-Q(2,3)*(i==j)*(l==m)
                        value+=p[i]*k[j]*p[l]*k[m]*S
        assert value==dot(p,p)*dot(k,k)
print("transverse stress contractions OK")
for A in (2,4,16,64,256):
    for t in (.5,.75,1.):
        phi=A*t+t*t/2
        X=2*phi*sin(.5/A)
        assert .45<X<1.25
        vals=[1-cos(phi*(sin(2*pi*j/2048+1/A)-sin(2*pi*j/2048))) for j in range(2048)]
        assert sum(vals)/len(vals)>=X*X/8-1e-12
        if t==.5:print("A, normalized squared increment at t=1/2",A,"%.10g"%(sum(vals)/len(vals)))
~~~

### 05 · 2026-12-31T08:47:36.362Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
temperature, n*temperature, injection, start-cost powers 11/4 1/2 0 13/4
transverse stress contractions OK
A, normalized squared increment at t=1/2 2 0.07597984141
A, normalized squared increment at t=1/2 4 0.06896783006
A, normalized squared increment at t=1/2 16 0.06341643954
A, normalized squared increment at t=1/2 64 0.06200299735
A, normalized squared increment at t=1/2 256 0.06164846485
~~~

### 06 · 2026-12-31T08:48:01.627Z · Remote command

~~~text
python3 pack.py 9274
~~~

Output

~~~text
9274 problems/fluid-dynamics/PC-009274-thermal-shear-besov-obstruction partial result 2026-12-31T08:48:00Z
~~~

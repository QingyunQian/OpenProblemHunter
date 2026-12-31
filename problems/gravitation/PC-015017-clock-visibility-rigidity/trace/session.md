# PC-15017 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the finite Fourier reconstruction, rank bound and phase ambiguity. Repeated contraction tests and the optical clock hold example. These are synthetic tests.

## Session events

### 01 · 2026-12-31T08:24:23.779Z · github.search_issues

~~~text
{"query":"\"PC-15017\" OR \"PC-015017\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:25:43.813Z · Web search

~~~text
{"type":"search","query":"clock visibility interferometry proper time converse visibility tomography common clock phase","queries":null}
~~~

### 03 · 2026-12-31T08:26:10.513Z · Manuscript input

[15017_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. What is observable
For balanced paths use the output probability
~~~

~~~text
## 2. Finite test
Assume $s\ne0$. On each of the three meridians
~~~

~~~text
## 3. Proof
Treat complex coefficients as vectors in $\mathbb R^2$ with dot product $\mathrm{Re}(\bar z w)$. For any fringe $v$ let $G$ be the real Gram matrix of the three Pauli coefficients, $p_i$ their inner products with the scalar coefficient and $g$ its squared norm. Then
~~~

~~~text
## 4. Separating gravity and checking the limitation
For stationary holds on vertically separated supports in a weak, nearly uniform field the leading proper-time difference is $g_{\rm lab}\Delta z\,T/c_{\rm light}^2$. More generally integrate $[\Delta\Phi-\Delta(v^2)/2]dt/c_{\rm light}^2$ in the same lab coordinates. For example, take a hypothetical optical gap $\omega/(2\pi)=4.30\times10^{14}$ Hz, $\Delta z=1$ m and $g_{\rm lab}=9.81$ m/s². A five-second hold predicts an equatorial ratio about $0.74$. The first zero occurs near $10.65$ s. These are design numbers with no assumption that such trapping and coherence have been achieved together.
~~~

### 04 · 2026-12-31T08:26:10.581Z · File input

[15017_verify.py](../trajectory/verify.py)

~~~python
"""Visibility-only test and phase calibration. Standard library."""
from math import sin, cos, sqrt, pi
from cmath import exp
from random import Random
rng=Random(173)
s=0.8
c=0.6
def vis(a,u,t):
    return abs(a[0]+a[3]*cos(t)+(u[0]*a[1]+u[1]*a[2])*sin(t))**2
def ft(v,k):
    return sum(x*exp(-2j*pi*k*j/9) for j,x in enumerate(v))/9
def test(a,b):
    err=0.
    for u in [(1,0),(0,1),(1/sqrt(2),1/sqrt(2))]:
        t=[2*pi*j/9 for j in range(9)]
        bv=[vis(b,u,x) for x in t]
        f=[vis(a,u,x)-y*(c*c+s*s*cos(x)**2) for x,y in zip(t,bv)]
        for k in [3,4]:
            assert abs(ft(f,k)+s*s/4*ft(bv,k-2))<1e-12
        err=max(err,max(map(abs,f)))
    return err
def sample():
    return [complex(rng.uniform(-.15,.15),rng.uniform(-.15,.15)) for _ in range(4)]
for _ in range(1000):
    test(sample(),sample())
print("Third and fourth harmonics for 1000 pairs of contractions OK")
for sign in [-1,1]:
    a=[.7*c,0,0,sign*.7j*s]
    b=[.7,0,0,0]
    assert test(a,b)<1e-14
    b[2]=.03j
    err=test(a,b)
    assert err>0
    print("adjoint choice",sign,"perturbed reference max residual %.9g"%err)
rate=2*pi*4.3e14*9.81/299792458**2
print("phase rate, ratio at 5 s, first zero in seconds","%.8g %.8g %.8g"%(rate,abs(cos(2.5*rate)),pi/rate))
~~~

### 05 · 2026-12-31T08:26:17.648Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Third and fourth harmonics for 1000 pairs of contractions OK
adjoint choice -1 perturbed reference max residual 0.000351
adjoint choice 1 perturbed reference max residual 0.000351
phase rate, ratio at 5 s, first zero in seconds 0.29490078 0.74031874 10.65305
~~~

### 06 · 2026-12-31T08:26:43.493Z · Remote command

~~~text
python3 pack.py 15017
~~~

Output

~~~text
15017 problems/gravitation/PC-015017-clock-visibility-rigidity partial result 2026-12-31T08:26:42Z
~~~

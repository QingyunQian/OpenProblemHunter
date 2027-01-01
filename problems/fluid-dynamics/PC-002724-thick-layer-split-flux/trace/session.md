# PC-2724 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002724/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked zero imposed vertical velocity dependence, the periodic scales, stationary energy budget and transfer signs. Reran the truncated shear equations and the two flux diagnostics.

## Session events

### 01 · 2026-12-31T08:16:39.743Z · github.search_issues

~~~text
{"query":"\"PC-2724\" OR \"PC-002724\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:16:46.245Z · Web search

~~~text
{"type":"search","query":null,"queries":["A thick periodic layer with simultaneous inverse and forward flux plateaux thick layer","2724 Absence of inverse energy cascade at ultra-large horizontal scales in thick fluid layers  arXiv 2026"]}
~~~

### 03 · 2026-12-31T08:23:20.266Z · Manuscript input

[2724_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Geometry and scales
Use mean kinetic energy $\langle|u|^2\rangle/2$, with normalized volume average. Fix the injection rate to one. Take integers $m\to\infty$ and set
~~~

~~~text
## 2. Forcing two sidebands
Write $W=\sum w_n e^{ins}$ and $w_0=1$. We seek a solution of
~~~

~~~text
## 3. Why the flux splits equally
Write $p_n=b_n b_{n+1}$. Then
~~~

~~~text
## 4. Signed fluxes and the responsible interactions
For $q<K<1$, the only retained velocity is $A\cos y\, b$. Its low-pass power loss, including drag, is $(1+\nu q^2)A^2/2$. Thus throughout the requested $q\ll K\ll 2\pi/H$ interval,
~~~

### 04 · 2026-12-31T08:23:20.351Z · File input

[2724_verify.py](../trajectory/verify.py)

~~~python
"""Finite Fourier diagnostics with a zero tail at 8N+1."""
from math import fsum
from fractions import Fraction as Q

e=[Q(x,25) for x in (9,12,20)]
p=[Q(x,5) for x in (4,-3,0)]
dot=lambda x,y:sum(a*b for a,b in zip(x,y))
assert dot(e,e)==dot(p,p)==1 and dot(e,p)==0
print('m   b2/b1   shear input   low flux   flux at sqrt(N)   total budget error')
for m in (2,4,8,16,32):
    N=m*m
    for i,w in enumerate((25*m**3,25*m**3,25*m)):
        assert (w*e[i]).denominator==(w*p[i]/N).denominator==1
    q=1/N
    v=N**-3
    M=8*N
    r=[0.]*(M+2)
    for n in range(M,1,-1):r[n]=1/(2*v*(n*n+q*q)+r[n+1])
    b=[0.,1+v*q*q]
    for n in range(2,M+2):b.append(r[n]*b[-1])
    F=v*(1+q*q)*b[1]+(1+b[2])/2
    shear=v*N*N/2
    A2=(1-shear)/(F*b[1])
    low=A2*b[1]/2
    def flux(k):
        return 1-shear-low-A2*v*fsum((n*n+q*q)*b[n]**2 for n in range(1,k+1))
    err=abs(flux(M))
    assert err<1e-10
    diff=abs(b[1]**2-b[2]**2)
    bound=2*v*((4+q*q)*b[1]*b[2]+fsum((2*n+1)*b[n]*b[n+1] for n in range(2,M)))
    assert diff<=bound+1e-11
    print(m,*('%.9g'%x for x in (b[2]/b[1],shear,-low,flux(m-1),err)))
assert abs(low-.5)<.002 and abs(flux(m-1)-.5)<.002
~~~

### 05 · 2026-12-31T08:23:39.188Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
m   b2/b1   shear input   low flux   flux at sqrt(N)   total budget error
2 0.967725043 0.125 -0.437083539 0.423389749 1.11022302e-16
4 0.99951075 0.03125 -0.484374542 0.48107077 2.77555756e-16
8 0.99999237 0.0078125 -0.49609375 0.49556413 2.22044605e-16
16 0.999999881 0.001953125 -0.499023437 0.498949677 2.22044605e-16
32 0.999999998 0.00048828125 -0.499755859 0.499746164 1.22124533e-15
~~~

### 06 · 2026-12-31T08:24:12.122Z · Remote command

~~~text
python3 pack.py 2724
~~~

Output

~~~text
2724 problems/fluid-dynamics/PC-002724-thick-layer-split-flux full solution 2026-12-31T08:24:10Z
~~~

## Revision · 2027-01-01 06:24:32 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15821#issuecomment-8250171197)

Distinguished stationarity under translation from turbulence, stability and selection under perturbations.

Exact stationary shear with simultaneous signed flux plateaux. Existence or selection of the turbulent regime remains open.

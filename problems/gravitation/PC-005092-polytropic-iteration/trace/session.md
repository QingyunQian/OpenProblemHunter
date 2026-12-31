# PC-5092 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005092/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the central regularity bootstrap, mass subtraction, unit eigenvalue exclusion, and transfer of the contraction to noncompact input supports. Repeated the numerical derivative tests.

## Session events

### 01 · 2026-12-31T08:24:23.585Z · github.search_issues

~~~text
{"query":"\"PC-5092\" OR \"PC-005092\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:25:37.610Z · Web search

~~~text
{"type":"search","query":"Einstein Vlasov polytrope convergent mass-preserving algorithm fixed point iterations","queries":null}
~~~

### 03 · 2026-12-31T08:29:59.236Z · Manuscript input

[5092_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Regime and topology
Fix $M>0$. Use the profile
~~~

~~~text
## 2. A scalar form of the map
Put $u=(\log E_0-\mu)/\eta$ in the Banach space of bounded continuous functions on $[0,\infty)$ with sup norm. Given a pair, this is
~~~

~~~text
## 3. Radial ground state in the limit
Consider the quotient
~~~

~~~text
## 4. The radial spectral gap
On the unit ball let $G$ denote the radial Dirichlet inverse of $-\Delta$. Explicitly
~~~

~~~text
## 5. Return to the full iteration
The implicit function theorem applied to $u-T_\eta u=0$ gives a nearby branch $u_\eta$. At positive $\eta$ the normalized matter is nonnegative and (1) gives a decreasing lapse variable wherever enclosed mass is positive. It starts positive and crosses zero once. Beyond that surface $m=1$, $P=0$, so $\mu=\frac12\log(1-2\eta/x)$ there. The equation $\mu=\log E_0$ fixes the surface at $x=1$. The denominator in (1) is positive. The moments come from one fixed amplitude multiplying the conserved-energy and angular-momentum profile, which gives a static Vlasov distribution.
~~~

### 04 · 2026-12-31T08:29:59.301Z · File input

[5092_verify.py](../trajectory/verify.py)

~~~python
"""Newtonian limit diagnostics only, on the unit interval."""
from math import fsum, sqrt

def check(k,ell,N):
    n=k+ell+1.5
    x=[(i+.5)/N for i in range(N)]
    w=[z**(2+2*ell)/N for z in x]
    def green(m):
        total=fsum(m)
        left=0.
        tail=[0.]*N
        for j in range(N-2,-1,-1):
            tail[j]=tail[j+1]+m[j+1]/x[j+1]
        y=[]
        for j,t in enumerate(m):
            left+=t
            y.append(left/x[j]+tail[j]-total)
        return y
    def map_u(u):
        a=[v*max(z,0.)**n for z,v in zip(u,w)]
        s=fsum(a)
        return green([v/s for v in a])
    u=[1-z*z for z in x]
    for _ in range(250):
        v=map_u(u)
        if max(abs(t-z) for t,z in zip(u,v))<1e-12:
            break
        u=v
    assert max(abs(t-z) for t,z in zip(u,map_u(u)))<2e-11
    mass=fsum(t*z**n for t,z in zip(w,u))
    def deriv(h):
        a=[n*t*z**(n-1)*y/mass for t,z,y in zip(w,u,h)]
        g=green(a)
        b=fsum(a)
        return [t-b*z for t,z in zip(g,u)]
    assert max(map(abs,deriv(u)))<1e-9
    h=[1-z for z in x]
    d=deriv(h)
    p,m=[map_u([z+e*t for z,t in zip(u,h)]) for e in [1e-4,-1e-4]]
    err=max(abs((a-b)/2e-4-c) for a,b,c in zip(p,m,d))
    assert err<1e-6
    for _ in range(55):
        h=deriv(h)
        f=max(map(abs,h))
        h=[t/f for t in h]
    assert 0<f<1
    print(k,ell,N,"%.6f %.6f %.3g"%(u[0],f,err))
print("k ell cells central_u power_ratio derivative_error")
for k,ell in [(1.2,0),(1.5,0),(1.5,1),(2,1)]:
    for N in (200,600):
        check(k,ell,N)
~~~

### 05 · 2026-12-31T08:30:17.231Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
k ell cells central_u power_ratio derivative_error
1.2 0 200 2.785144 0.567524 5.88e-10
1.2 0 600 2.784835 0.567446 5.9e-10
1.5 0 200 3.417966 0.618731 4.91e-10
1.5 0 600 3.417343 0.618614 5.09e-10
1.5 1 200 1.432693 0.602612 1.54e-10
1.5 1 600 1.432674 0.602568 1.55e-10
2 1 200 1.720017 0.648826 1.51e-10
2 1 600 1.719972 0.648772 1.62e-10
~~~

### 06 · 2026-12-31T08:30:40.319Z · Remote command

~~~text
python3 pack.py 5092
~~~

Output

~~~text
5092 problems/gravitation/PC-005092-polytropic-iteration partial result 2026-12-31T08:30:39Z
~~~

# PC-91252 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/11214) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Review checked the two weighted Fourier isomorphisms, compact remainder and extension through zero contrast. The prior small-contrast proof is explicitly distinguished.

## Session events

### 01 · 2026-12-31T06:40:35.581Z · github.search_issues

~~~text
{"query":"\"PC-91252\" OR \"PC-091252\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:43:32.319Z · Web search

~~~text
{"type":"search","query":"two angular spectra Boussinesq internal buoyancy profile monotone shell inverse Dirichlet problem two spectra local uniqueness decreasing weights 2026","queries":null}
~~~

### 03 · 2026-12-31T06:44:47.605Z · Manuscript input

[91252_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Results
Use the profiles $\rho>0,\ \rho'<0$ of PC-91252. Write
~~~

~~~text
## 2. Spectral differences
Set $a=3/2$ or $5/2$, $N=n\pi$ and write $\Lambda_{a,n}=T^2\lambda_{\ell,n}$, with $\ell=a-1/2$. The Dirichlet problem in the travel variable has potential
~~~

~~~text
## 3. A Fredholm operator at arbitrary contrast
Write $F=E+O$ for the symmetric and antisymmetric parts under $t\mapsto1-t$. Put $d(t)=t(1-t)$ and take as domain the Hilbert space
~~~

~~~text
## 4. Analytic continuation of injectivity
Fix $b=p-1$. On the diagonal pair $p_0=p_1=1+e b$, divide rows two and three of (3) by $e$, retaining the first row. Denote the resulting family by $L(e)$. It extends real analytically across $e=0$, as do its triangular principal terms and compact remainders. Indeed the eigenfunctions at zero contrast are independent of the angular degree, and all differences in (2) vanish there. Cauchy's estimate preserves the $O(1/N)$ bounds on the divided tails on a smaller complex disk. In (4) the divided primitive uses $2b+e b^2$ after centering. At $e=0$ it still has the strict sign and simple endpoint zeros, since $b'>0$.
~~~

~~~text
## 5. Local stability and density
Define the regular set by the condition that the undivided operator (3) for the diagonal pair is bounded below. This is open by operator norm continuity. The segment result of §4 makes it dense by approaching $e=1$ from below on each segment.
~~~

~~~text
## 6. A finite-dimensional restriction on any global ambiguity
For every compact class of admissible profiles in $C^5$ there is an integer $m$ such that equality of the two spectra and of the moments $\int_0^1 t^j X(t)\,dt$, $0\le j\le m$, forces equality of profiles in the class. These moments are extra data in this corollary.
~~~

### 04 · 2026-12-31T06:44:48.054Z · File input

[91252_verify.py](../trajectory/verify.py)

~~~python
"""Rational checks of the travel-coordinate principal multipliers and folded kernel."""
from fractions import Fraction as F
from math import comb

def value(p,x):
    ans=F(0)
    for c in reversed(p): ans=ans*x+c
    return ans

def integral(p,x=F(1)):
    return sum(F(c,j+1)*x**(j+1) for j,c in enumerate(p))

def centered_primitive(p):
    return [F(0),p[0]-integral(p)]+[F(c,j+1) for j,c in enumerate(p) if j]

def square(p):
    out=[F(0)]*(2*len(p)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(p): out[i+j]+=a*b
    return out

def reflect(p):
    return [(-1)**i*sum(comb(j,i)*p[j] for j in range(i,len(p))) for i in range(len(p))]

trials=0
for b in [[F(-1,2),1],[-3,2,6],[F(-3,2),1,0,4]]:
    assert integral(b)==0
    a=[F(x-y,2) for x,y in zip(reflect(b),b)]
    for i in range(1,41):
        t=F(i,80)
        # Integral over y in [0,1/2] of a(|t-y|)-a(t+y).
        row=integral(a,t)+integral(a,F(1,2)-t)-integral(a,t+F(1,2))+integral(a,t)
        assert row==2*integral(a,t)>0
        for j in range(1,41):
            y=F(j,80)
            assert value(a,abs(t-y))-value(a,t+y)>0
        for e in [F(0),F(1,100),F(1,10),F(3,10)]:
            p=[c*e for c in b]
            p[0]+=1
            assert p[0]>0
            q=centered_primitive(square(p))
            q1=centered_primitive(b)
            q2=centered_primitive(square(b))
            for x in (t,1-t):
                assert value(q,x)==e*(2*value(q1,x)+e*value(q2,x))
                assert 2*value(q1,x)+e*value(q2,x)<0
            trials+=1
print("folded row sums",120,"positive kernel pairs",4800)
print("travel multipliers including e=0",trials)

# The coefficient of N^{-1}sin(2Nt) in the derivative of the normalized square.
# y = sin + b1*cos/N + b2*sin/N^2
# y'= N*cos - b1*sin + d1*cos/N
for q in range(-3,4):
    for Q in range(-3,4):
        for q0 in range(-3,4):
            b1=-F(Q,2)
            b2=F(q+q0,4)-F(Q*Q,8)
            d1=F(q0-q,4)-F(Q*Q,8)
            assert 2*(b2+d1-b1*b1)-q0==-Q*Q
print("normalized WKB coefficient checks",343)
~~~

### 05 · 2026-12-31T06:45:09.015Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
folded row sums 120 positive kernel pairs 4800
travel multipliers including e=0 480
normalized WKB coefficient checks 343
~~~

### 06 · 2026-12-31T06:45:56.637Z · Remote command

~~~text
python3 pack.py 91252
~~~

Output

~~~text
91252 problems/fluid-dynamics/PC-091252-generic-two-spectrum-uniqueness partial result 2026-12-31T06:45:54Z
~~~

# PC-11354 · Research session and revision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Final revised manuscript](../submission/solution.md) · [Original archive](https://github.com/QingyunQian/OpenProblemHunter/tree/acca96ab4c5b5536d217ae014619ecda67ec725c/problems/soft-matter/PC-011354-pore-inversion-and-ambiguity)

## Revision following review

I withdraw the full-solution claim and now state the model restrictions at the start, including in the archive. Section 4 derives the integrated short-lag covariance formula, explains the simultaneous two-probe observation it requires, and states why one-point spectroscopy does not provide it. Sections 2 and 5 give the hazard bound and the salol limitation. The wall and state checks in §5 are proposed diagnostics without a sufficiency claim.

[Revision events](../trajectory/revision_events.txt) · [Revised manuscript input](../trajectory/revision.json) · [Remote verification input](../submission/verify.py) · [Result](../check_output.txt)

Additional verification of the revised manuscript ran from 2026-12-31T09:13:57Z to 2026-12-31T09:13:57Z UTC. Earlier claims, code and output below document the original submission. The revised statement above supersedes any earlier wording. Original artifacts are available in the pinned original archive.

## Original submission (superseded)

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the distinction between persistence and a connected two-site measurement. Repeated the certified Taylor bounds and the two inversions.

## Session events

### 01 · 2026-12-31T08:31:15.565Z · github.search_issues

~~~text
{"query":"\"PC-11354\" OR \"PC-011354\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:31:19.671Z · Web search

~~~text
{"type":"search","query":"point to set hole confinement four point dynamic length identification","queries":null}
~~~

### 03 · 2026-12-31T08:32:58.332Z · Manuscript input

[11354_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Which length and which measurements?
Use a local persistence indicator $P_x(t)$ equal to one if the initially observed molecular environment at $x$ has not rearranged by lag $t$. Use a fixed definition of rearrangement, probe and time resolution across the series. Define the bulk alpha time by $\mathbb E P_x(t_\alpha)=e^{-1}$, and for distinct probes put
~~~

~~~text
## 2. A geometric restriction model
At a specified equilibrium state suppose candidate cooperative events have homogeneous Poisson centers in space and time with mark intensity $\rho(da)$ per unit volume per unit time. The space needed for an event is a ball of radius $a$. Assume finite nonzero intensity supported on a bounded interval of positive radii. A tagged probe in this ball rearranges with probability $p(a)\in(0,1]$, independently for distinct probes conditional on the event. Events in a pore occur at the same rate per admissible center as in bulk, and only if the entire ball fits. No wall mobility coefficient is introduced.
~~~

~~~text
## 3. Exact nonidentifiability even for neutral walls
For a pore $\Omega$, let $\Omega_a$ be its erosion by radius $a$, the set of admissible centers. The local one-point function is
~~~

~~~text
## 4. Sufficient measurements and exact inversion
Consider spherical cavities of radius $R$ ($d=3$) or long cylindrical pores away from the ends ($d=2$, per unit axial length, equivalently periodic along a long axis). The fraction of admissible centers is $G_d(R,a)=(1-a/R)_+^d$. Take the initial slope of the volume-averaged persistence, or equivalently the average of the individual hazards, to obtain
~~~

~~~text
## 5. Testing an attribution
The attribution to restriction of cooperative regions is conditional. At a common temperature, compare pressures, density, composition and equilibrium history, including capillary pressure and any aging. If the state changes with radius one needs independently matched bulk references or an independently calibrated state correction. A measured immobile layer can alter the available geometry. It cannot be subtracted as a fixed thickness solely because that improves the collapse. Local packing, local relaxation and filling profiles for different wall chemistries should establish the accessible domain and residual wall response.
~~~

### 04 · 2026-12-31T08:32:58.416Z · File input

[11354_verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/acca96ab4c5b5536d217ae014619ecda67ec725c/problems/soft-matter/PC-011354-pore-inversion-and-ambiguity/trajectory/verify.py)

~~~python
"""Exact two-size inversion and rigorous length brackets."""
from fractions import Fraction as F
from math import factorial

def mul(u,v):
    a=[F(0)]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):a[i+j]+=x*y
    return a
def integral(p,k,l,h):
    return sum(x*F(h**(i+k+1)-l**(i+k+1),i+k+1) for i,x in enumerate(p))

def bracket(lam,k):
    out=0
    for l,h in ((0,2),(2,6)):
        j=[F(0)]*4
        for a,w in zip((1,3),lam):
            if l>=2*a:continue
            j[0]+=w
            j[1]-=w*F(3,4*a)
            j[3]+=w*F(1,16*a**3)
        p=[F(1)]
        for m in range(1,19):
            p=mul(p,j)
            out+=integral(p,k,l,h)/factorial(m)
    return out,out+F(3,factorial(19))*integral([1],k,0,6)

def pore(R,d,weights):
    return sum(w*max(0,1-F(a,R))**d for a,w in zip((1,3),weights))

for p,lower in ((F(1),1289),(F(1,100),715)):
    mu=[F(1,2)]*2
    lam=[mu[0],mu[1]*p]
    # Divide H2 by the volume factor 4*pi/3.
    for weights in (mu,[lam[0],27*lam[1]]):
        a=pore(2,3,weights)*8
        b=(pore(4,3,weights)-a*F(3,4)**3)*64
        assert [a,b]==weights
        for R in (3,5,8):
            assert pore(R,2,[a,b])==pore(R,2,weights)
        print("recovered weights",str(a),str(b))
    l2,h2=bracket(lam,2)
    l4,h4=bracket(lam,4)
    assert F(lower,1000)**2<l4/(6*h2)<=h4/(6*l2)<F(lower+1,1000)**2
    print("p(3) =",str(p),"certified xi between",lower/1000,"and",(lower+1)/1000)
~~~

### 05 · 2026-12-31T08:33:09.797Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
recovered weights 1/2 1/2
recovered weights 1/2 27/2
p(3) = 1 certified xi between 1.289 and 1.29
recovered weights 1/2 1/2
recovered weights 1/2 27/200
p(3) = 1/100 certified xi between 0.715 and 0.716
~~~

### 06 · 2026-12-31T08:33:30.693Z · Remote command

~~~text
python3 pack.py 11354
~~~

Output

~~~text
11354 problems/soft-matter/PC-011354-pore-inversion-and-ambiguity full solution 2026-12-31T08:33:29Z
~~~

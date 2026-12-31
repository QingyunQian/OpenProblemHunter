# PC-11200 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011200/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the stationary mixture under phase and frame changes, the signed third-order identity, and the derivative limit. Reran the coefficient, kernel and weighted slope tests.

## Session events

### 01 · 2026-12-31T08:24:23.930Z · github.search_issues

~~~text
{"query":"\"PC-11200\" OR \"PC-011200\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:25:19.994Z · Web search

~~~text
{"type":"search","query":"four fifths law construction forced stationary shear counterexample nonuniversal second-order exponents","queries":null}
~~~

### 03 · 2026-12-31T08:25:31.117Z · Manuscript input

[11200_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Two forcing rules
A negative answer needs only two different nonzero exponents for one order. The examples below use random amplitudes, orientations and frequencies, with feedback on one large-scale velocity coefficient. There is no small-scale forcing. The key is that uniform integrability of power input as viscosity decreases is not assumed.
~~~

~~~text
## 2. Type A carries a strictly positive limiting flux
Use the third velocity component $U\chi(hU)\operatorname{Re}(e^{ix}W(y))$, with
~~~

~~~text
## 3. Type B sets the second-order exponent
The third component now equals $\operatorname{Re}(e^{i(x+\omega t)}V_\nu(y))$, where
~~~

~~~text
## 4. Signed third moment
Here is a direct check of the four-fifths law. With $D=\langle|\delta u|^2\rangle$ and $F=\langle\delta u_\parallel|\delta u|^2\rangle$, subtracting the two velocity equations, multiplying by twice the increment and averaging gives
~~~

### 04 · 2026-12-31T08:25:31.182Z · File input

[11200_verify.py](../trajectory/verify.py)

~~~python
"""Finite checks for the two single-shell Navier-Stokes laws."""
from math import sin,cos,cosh,sinh,sqrt,exp,fsum,pi
for N in (8,32,128,512):
    M=8*N
    v=N**-3
    r=[0.]*(M+2)
    for n in range(M,0,-1):r[n]=1/(r[n+1]+2*v*(1+n*n))
    b=[1/(v+r[1])]
    for n in range(1,M+2):b.append(r[n]*b[-1])
    power=v*(b[0]**2+2*fsum((1+n*n)*b[n]**2 for n in range(1,M+1)))
    assert abs(power-b[0])<1e-10
    E=b[0]**2+2*fsum(x*x for x in b[1:])
    print("A N, b0, norm squared/N",N,"%.10g"%b[0],"%.8g"%(E/N))
for h in (.1,.25,.8):
    for y in (0,.7,pi):
        w=1+2*fsum(exp(-n*h)*cos(n*y) for n in range(1,500))
        assert abs(w-sinh(h)/(cosh(h)-cos(y)))<1e-10
print('Poisson kernel check OK')
def ker(x):
    if x<.15:
        x2=x*x
        return x2*(1/30+x2*(-1/840+x2/45360)),x2*(1/15+x2*(-1/210+x2/7560))
    k=(sin(x)-x*cos(x))/x**3
    return 1/3-k,3*k-sin(x)/x
print("model spectral weights n^(-1-alpha), 200000 terms plus constant kernel tail")
for a in (.5,2/3):
    M=200000
    for r in (.1,.02,.004):
        s=(M+.5)**(-a)/(3*a)
        d=0
        for n in range(1,M+1):
            k,l=ker(r*sqrt(n*n+1))
            s+=n**(-1-a)*k
            d+=n**(-1-a)*l
        print("alpha %.8g r %.4f scaled %.8f log slope %.8f"%(a,r,s/r**a,d/s))
    assert abs(d/s-a)<.002
~~~

### 05 · 2026-12-31T08:25:38.006Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
A N, b0, norm squared/N 8 0.9999990464 2.0130832
A N, b0, norm squared/N 32 0.9999999998 2.0424338
A N, b0, norm squared/N 128 1 2.044289
A N, b0, norm squared/N 512 1 2.044405
Poisson kernel check OK
model spectral weights n^(-1-alpha), 200000 terms plus constant kernel tail
alpha 0.5 r 0.1000 scaled 0.47955283 log slope 0.50611280
alpha 0.5 r 0.0200 scaled 0.47766234 log slope 0.50063918
alpha 0.5 r 0.0040 scaled 0.47747259 log slope 0.50006074
alpha 0.66666667 r 0.1000 scaled 0.33134435 log slope 0.67640220
alpha 0.66666667 r 0.0200 scaled 0.32910130 log slope 0.66794964
alpha 0.66666667 r 0.0040 scaled 0.32881743 log slope 0.66682227
~~~

### 06 · 2026-12-31T08:25:59.263Z · Remote command

~~~text
python3 pack.py 11200
~~~

Output

~~~text
11200 problems/fluid-dynamics/PC-011200-forcing-dependent-longitudinal-exponent full solution 2026-12-31T08:25:58Z
~~~

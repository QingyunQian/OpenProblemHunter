# PC-91125 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Reviewed the positive test construction, interpolation with repeated poles and the pressure-profile sharpness claim against the earlier restricted recovery. Repeated the coefficient and continuation checks.

## Session events

### 01 · 2026-12-31T06:50:04.350Z · github.search_issues

~~~text
{"query":"\"PC-91125\" OR \"PC-091125\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:51:03.973Z · Web search

~~~text
{"type":"search","query":"thermal ratio collisionless filtration pressure inverse Maxwellian Laplace completely monotone extrapolation beyond interval 2026 Brown Grabovsky","queries":null}
~~~

### 03 · 2026-12-31T07:10:16.261Z · github.search_issues

~~~text
{"query":"\"PC-91125\" OR \"PC-091125\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 04 · 2026-12-31T07:11:31.179Z · Manuscript input

[91125_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Result and starting facts
Let $p=5/2$, $L=\log(1/\epsilon)$ and let $\nu_L$ be the image of $L\mu_L$ under $x=L\beta$ for an arbitrary feasible family or sequence. Pass to any vaguely convergent subsequence with limit $\nu$ and put
~~~

~~~text
## 2. An initial exponential estimate on a linear interval
For every $0<a<1$ there exist $\eta>0$ and $C$ such that
~~~

~~~text
## 3. A family of positive tests
Fix $a$ as above. Put $k_a=(\int_{a+1}^\infty [(u^2-a^2)(u^2-(a+1)^2)]^{-1/2}du)^{-1}$. Use the slit measure
~~~

~~~text
## 4. Uniform control of the positive tests
The key bound is
~~~

~~~text
## 5. Matching the growth of the test to the interpolation error
Only $h=a$ is needed henceforth. Write $B=B_a$, $b=b_a$, $W=W_a$. Define
~~~

~~~text
## 6. Continuation at fixed complex observation points
For $\Re z>0$, off $[\delta,1-\delta]$, put
~~~

### 05 · 2026-12-31T07:11:31.255Z · File input

[91125_verify.py](../trajectory/verify.py)

~~~python
"""Exact algebra checks for the half-frequency kernel and doubled interpolation."""
from fractions import Fraction as Q
from math import prod, comb, log, exp, pi, sqrt

def sign_kernel(x,y):
    # Temperatures x^2,y^2, so powers 3/2 and 5/2 are integral.
    return (x**5+y**5-Q(5,2)*(x**3*y*y+y**3*x*x))/2

for y in range(1,51):
    for x in range(4*y,4*y+25):
        assert sign_kernel(x,y)>=Q(1,4)*x**5
for n in range(1,25):
    a=Q(9,10)
    assert sum(comb(n,j)*a**j*(1+a)**(n-j) for j in range(n+1))==(1+2*a)**n
print("symmetric positive-tail tests",1250,"finite-difference costs",24)

for n in [1,2,4,7,10]:
    a=Q(7,8)
    lambdas=[Q(j+1,2*(n+1)) for j in range(n)]
    v=[2*x+a for x in lambdas]
    sigma=[x/2 for x in v]
    def B(s):
        return prod((s-u)/(s+u) for u in sigma)
    r=[-2*u*prod((u+w)/(u-w) for w in sigma if w!=u) for u in sigma]
    G=[[1/(x+y) for y in sigma] for x in sigma]
    inv=[[r[i]*r[j]*G[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            assert sum(G[i][k]*inv[k][j] for k in range(n))==int(i==j)
    for s in [Q(3),Q(7,3),Q(4,13)]:
        assert B(s)==1+sum(b/(s+u) for b,u in zip(r,sigma))
    # B(s/2)^2/(s+a+z): simple pole -a-z and double poles -v_i.
    z=Q(23,7)
    lead=1/B((a+z)/2)**2
    c2=[4*b*b/(a+z-u) for b,u in zip(r,v)]
    c1=[]
    for i,u in enumerate(v):
        reg=1+sum(2*r[j]/(w-u) for j,w in enumerate(v) if i!=j)
        c1.append(4*r[i]*reg/(a+z-u)-c2[i]/(a+z-u))
    for s in [Q(0),Q(5,17),Q(7,2),Q(11)]:
        assert B(s/2)**2/(s+a+z)==lead/(s+a+z)+sum(c1[j]/(s+u)+c2[j]/(s+u)**2 for j,u in enumerate(v))
    print("Gram inverse and doubled partial fractions OK, n =",n)

# Independent approximate value using the arithmetic-geometric mean.
a,b=1.0,sqrt(3)/2
for j in range(7):
    a,b=(a+b)/2,sqrt(a*b)
kappa=4*a/pi
assert 1.1864<kappa<1.1865
print("2/K(1/2) approximately %.9f, previous general rate %.9f"%(kappa,2/pi))
~~~

### 06 · 2026-12-31T07:11:38.747Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
symmetric positive-tail tests 1250 finite-difference costs 24
Gram inverse and doubled partial fractions OK, n = 1
Gram inverse and doubled partial fractions OK, n = 2
Gram inverse and doubled partial fractions OK, n = 4
Gram inverse and doubled partial fractions OK, n = 7
Gram inverse and doubled partial fractions OK, n = 10
2/K(1/2) approximately 1.186415292, previous general rate 0.636619772
~~~

### 07 · 2026-12-31T07:12:04.838Z · Remote command

~~~text
python3 pack.py 91125
~~~

Output

~~~text
91125 problems/plasma/PC-091125-sharp-pressure-residual-rate partial result 2026-12-31T07:12:02Z
~~~

# PC-91182 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/10647) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Compared the exact reduction to a rational slot with the earlier degree bounds. Checked the derivative irreducibility theorem and the local Taylor argument at poles. Repeated the polynomial and valuation checks.

## Session events

### 01 · 2026-12-31T07:10:23.339Z · github.search_issues

~~~text
{"query":"\"PC-91182\" OR \"PC-091182\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T07:19:02.466Z · Web search

~~~text
{"type":"search","query":null,"queries":["inertial wave triads rotating sphere exact resonances axisymmetric Jacobi 2026","Nguyen Dang Jacobi Legendre derivatives Galois Theorem 1.5 arxiv 2611.35364"]}
~~~

### 03 · 2026-12-31T07:19:05.306Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2611.35364v2","pattern":"Theorem 1.5"}
~~~

### 04 · 2026-12-31T07:21:28.690Z · Manuscript input

[91182_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Statement and inputs
**Theorem.** For polynomial modes of the rigid ball in PC-91182 with all three frequencies nonzero, a component triple with
~~~

~~~text
## 2. Local separation at a pole
Normalize $|p|_p=p^{-1}$ and work in an algebraic closure of $\mathbb Q_p$. Take a Jacobi polynomial $Y=P_n^{(a,b)}$ with nonnegative integer parameters. If $u$ is a root with $|u|_p>1$, any other root $v$ satisfies
~~~

~~~text
## 3. The axial orbit gives a contradiction
Write the match as $\alpha+y=r$, with $\alpha$ axial, $y$ the remaining irrational and $r$ rational as above, absorbing an overall sign. For axial pressure degree $L\ge3$ let $D=2\lfloor(L-1)/2\rfloor$. By [Nguyen-Dang, Theorem 1.5, v2 p. 3](https://arxiv.org/pdf/2611.35364v2#page=3), $P'_L$ after removing any parity zero is irreducible over $\mathbb Q$. Thus all $D$ nonzero roots, including each opposite pair, are conjugates of $\alpha$. In particular each translates into the **same** signed Jacobi block for $y$.
~~~

### 05 · 2026-12-31T07:21:28.757Z · File input

[91182_verify.py](../trajectory/verify.py)

~~~python
"""Exact Jacobi ODE and pole-budget sanity checks. Standard library."""
from math import comb


def jacobi(n, a, b):
    # ascending coefficients of 2^n P_n^(a,b)
    y = [0]*(n+1)
    for j in range(n+1):
        c = comb(n+a,n-j)*comb(n+b,j)
        for k in range(j+1):
            for t in range(n-j+1):
                y[k+t] += c*comb(j,k)*(-1)**(j-k)*comb(n-j,t)
    return y


def ode(n,a,b):
    y=jacobi(n,a,b)
    assert y[n]==comb(2*n+a+b,n)
    y.extend([0,0])
    for k in range(n+1):
        x=(k+2)*(k+1)*y[k+2]+(b-a)*(k+1)*y[k+1]
        x+=(n*(n+a+b+1)-k*(k+a+b+1))*y[k]
        assert x==0
    return y


def val(x,p):
    s=0
    while not x%p:
        s+=1
        x//=p
    return s


blocks=0
for n in range(1,24):
    for m in range(1,13):
        ode(n,m-1,m+1)
        blocks+=1
for L in range(3,50):
    y=ode(L-1,1,1)
    D=2*((L-1)//2)
    assert y[(L-1)%2]!=0 and (L%2 or y[0]==0)
    assert -2*y[L-3]*(2*L-1)==y[L-1]*(L-1)*(L-2)
    assert 5*(L-1)*(L-2) >= D*(2*L-1)
print("Jacobi coefficient and differential checks",blocks,"asymmetric and",47,"axial")
for L in range(3,501):
    D=2*((L-1)//2)
    c=comb(2*L,L-1)
    assert (2*L)**4 < 5**(3*D)
    for p in (3,5,7,11,13,17,19,23,29,31):
        a=2 if p==3 else 1
        assert p**val(c,p) <= 2*L
        assert val(c,p)*(p-1) < D*(a*(p-1)-1)
print("pole budgets L=3..500, ten odd primes PASS")
for p in (3,5,7,11,13):
    v=0
    for k in range(1,10001):
        v+=val(k,p)
        assert (p-1)*v<=k-1
print("factorial valuation checks 50000 PASS")
~~~

### 06 · 2026-12-31T07:22:08.459Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Jacobi coefficient and differential checks 276 asymmetric and 47 axial
pole budgets L=3..500, ten odd primes PASS
factorial valuation checks 50000 PASS
~~~

### 07 · 2026-12-31T07:22:55.715Z · Remote command

~~~text
python3 pack.py 91182
~~~

Output

~~~text
91182 problems/fluid-dynamics/PC-091182-axisymmetric-exclusion partial result 2026-12-31T07:22:48Z
~~~

# PC-2053 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002053/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Compared earlier contact and delay-time results and the scope of the card. Checked the resonance weighting, complementary moments and the orthogonal ensemble. Repeated the anticommutation and tangent calculations.

## Session events

### 01 · 2026-12-31T08:57:41.814Z · github.search_issues

~~~text
{"query":"\"PC-2053\" OR \"PC-002053\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:57:49.972Z · Web search

~~~text
{"type":"search","query":"Chalker Coddington point contact Weyl multifractality parabolic exponents rigorous","queries":null}
~~~

### 03 · 2026-12-31T09:01:49.570Z · Web search

~~~text
{"type":"search","query":"time delay eigenfunction intensity relation one point contact multifractality Ossipov Fyodorov perfect coupling lattice scattering IQHE closed wavefunction exponent","queries":null}
~~~

### 04 · 2026-12-31T09:06:18.275Z · Web openPage

~~~text
{"type":"openPage","url":"https://arxiv.org/abs/cond-mat/0411576"}
~~~

### 05 · 2026-12-31T09:07:06.559Z · Manuscript input

[2053_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The exact observables
Let $D$ be the number of links, proportional to $L^2$ at fixed aspect ratio. Choose a uniform eigenvector of the closed critical network with independent uniform link phases and put $p_i=|\psi(i)|^2$. Write
~~~

~~~text
## 2. An exact missing condition
If $A_q,A_{1-q}$ have a common power exponent $\Delta_q$ and $C_q$ has exponent $2h(q)$, with exponents defined by negative logarithm divided by $\log L$, then
~~~

~~~text
## 3. A family of orthogonal bases with prescribed conditional exponents
Set $h(q)=q(1-q)/4$, $g(q)=q(1-q)(2q-1)/32$ and $h_s=h+s g$ for $-1\le s\le1$. Each $h_s$ is strictly concave, zero at the endpoints, and $h_s(q)+h_s(1-q)=2h(q)$. I construct real orthogonal bases in dimension $D=L^2$, $L=2^{n^2}$, for which **every column** satisfies
~~~

~~~text
## 4. Same complementary exponents, different analytic closed exponents
One ensemble simply takes $s=0$. In a second ensemble choose $s=k/n$, $-n\le k\le n$, with probabilities proportional to $L^{-s^2}$. One can randomly permute the links in both ensembles, so all ordered distinct pairs of positions give the same averaged complementary intensity moment. In both ensembles the exponent of $\mathbb E[F_q F_{1-q}]$ is $2h(q)$ by (3). In the second the exponent of $\mathbb E F_q$ is
~~~

### 06 · 2026-12-31T09:07:06.618Z · File input

[2053_verify.py](../trajectory/verify.py)

~~~python
"""Finite exact checks of the hidden-exponent construction."""
from fractions import Fraction as Q
from itertools import product


def gamma(x,j):
    return x^(1<<j),(-1)**bin(x% (1<<j)).count("1")


def h(t,s):
    return t*(1-t)*(Q(1,4)+s*(2*t-1)/32)


def derivative(t,s):
    return (1-2*t)/4+s*(-6*t*t+6*t-1)/32


def run():
    count = 0
    for n in range(2,10):
        for x in range(1<<(n+1)):
            for j in range(n+1):
                y,a = gamma(x,j)
                assert gamma(y,j) == (x,a)
                for k in range(j):
                    u,b = gamma(y,k)
                    v,c = gamma(x,k)
                    w,d = gamma(v,j)
                    assert u==w and a*b == -c*d
                    count += 1
    print("Anticommuting pairs on basis vectors:",count)
    mesh = [Q(i,20) for i in range(21)]
    for q in mesh:
        g = q*(1-q)*(2*q-1)/32
        assert h(q,-g/2)+(g/2)**2 == h(q,0)-g*g/4
        for s in [2*i-1 for i in mesh]:
            assert h(q,s)+h(1-q,s)==2*h(q,0)
            assert h(q,s)+s*s >= h(q,0)-g*g/4
            for t in mesh:
                a = h(t,s)-t*derivative(t,s)
                b = h(t,s)+(1-t)*derivative(t,s)
                assert 0 <= a <= 1 and 0 <= b <= 1
                tangent = a*(1-q)+b*q
                assert tangent >= h(q,s)
                if t==q:
                    assert tangent==h(q,s)
    print("Rational tangent and optimizer inequalities:",len(mesh)**3)
    print("PASS")


if __name__=="__main__":
    run()
~~~

### 07 · 2026-12-31T09:07:16.782Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Anticommuting pairs on basis vectors: 75768
Rational tangent and optimizer inequalities: 9261
PASS
~~~

### 08 · 2026-12-31T09:07:35.941Z · Remote command

~~~text
python3 pack.py 2053
~~~

Output

~~~text
2053 problems/condensed-matter/PC-002053-contact-closed-moment-obstruction partial result 2026-12-31T09:07:34Z
~~~

### 09 · 2026-12-31T09:08:08.538Z · github.search_issues

~~~text
{"query":"\"PC-2053\" OR \"PC-002053\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

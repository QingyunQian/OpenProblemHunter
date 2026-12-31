# PC-91583 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked lexicographic indexing, normalization by factorials and the real self-adjoint restriction used for the Takagi vector. Repeated the independent modular rank checks through 32 modes.

## Session events

### 01 · 2026-12-31T08:44:25.169Z · github.search_issues

~~~text
{"query":"\"PC-91583\" OR \"PC-091583\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:44:32.827Z · Web search

~~~text
{"type":"search","query":"Gaussian unitary orbit maximal stabilizer equal phase two photon cutoff","queries":null}
~~~

### 03 · 2026-12-31T08:46:36.986Z · Manuscript input

[91583_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The quadratic polynomial of this particular state
Use the Bargmann convention $a_j^\dagger=z_j$, $a_j=\partial_{z_j}$, so an occupation word contributes $z^{\mathbf n}/\sqrt{\prod n_i!}$. Reverse the mode numbering **after** ordering the words, so new mode 1 varies fastest. Set $T_i=i(i+1)/2$ and $\zeta=e^{2\pi i/J}$. Divide out the common vacuum amplitude. The linear monomial of mode $i$ has phase $\zeta^{T_i}$ and the degree-two monomial with $i\ge j$ has phase $\zeta^{T_i+j}$. Indeed there are $T_i$ words supported on the first $i-1$ new modes. The next block begins with the single photon in mode $i$, followed by the pairs $(i,1),\ldots,(i,i)$.
~~~

~~~text
## 2. Reduction to an antilinear eigenvector
Suppose $HP=0$ in the full Bargmann space, denoting the transformed parameters again by $c,A,B,u$. Its degree-four term is the product of $\tfrac12 z^{\mathsf T}Bz$ with the nonzero degree-two part of $P$. The polynomial ring is an integral domain and $B$ is symmetric, so $B=0$. The degree-three term then forces $u=0$ the same way. The constant term forces $c=0$. The linear and quadratic terms are now precisely
~~~

~~~text
## 3. The row obstruction
Put $s=\sqrt2-1$. Subtract $q_j\sum_i x_i=0$ from row $j$ of (2). The result is
~~~

### 04 · 2026-12-31T08:46:37.119Z · File input

[91583_verify.py](../trajectory/verify.py)

~~~python
"""Independent checks of phase ordering and the antilinear cyclic span."""
from itertools import combinations_with_replacement
from math import isqrt


def prime(n):
    return n >= 2 and all(n % r for r in range(2,isqrt(n)+1))


def field(J):
    # Evaluate a primitive (8J)-th root as g. Sqrt(2) is g^J + g^(-J).
    n = 8*J
    p = n+1
    while not prime(p):
        p += n
    div = [d for d in range(2,n+1) if n % d == 0 and prime(d)]
    for a in range(2,p):
        g = pow(a,(p-1)//n,p)
        if all(pow(g,n//d,p)!=1 for d in div):
            assert pow(g,n,p) == 1
            s = (pow(g,J,p)+pow(g,7*J,p))%p
            assert s*s % p == 2
            return p,pow(g,8,p),s
    raise AssertionError


def rank(rows,p):
    m = len(rows[0])
    r = 0
    for j in range(m):
        k = next((i for i in range(r,len(rows)) if rows[i][j]%p),None)
        if k is None:
            continue
        rows[k],rows[r] = rows[r],rows[k]
        a = pow(rows[r][j],p-2,p)
        for i in range(r+1,len(rows)):
            z = rows[i][j]*a % p
            rows[i] = [(x-z*y)%p for x,y in zip(rows[i],rows[r])]
        r += 1
    return r


def check(m):
    labels = []
    for k in range(3):
        for w in combinations_with_replacement(range(m),k):
            labels.append(tuple(w.count(i) for i in range(m)))
    index = {w:j for j,w in enumerate(sorted(labels))}
    J = len(labels)
    p,z,s = field(J)
    E = [[int(k==m-i-1) for k in range(m)] for i in range(m)]
    linear = [index[tuple(e)] for e in E]
    deg = []
    for i,e in enumerate(E):
        row = []
        for j,f in enumerate(E):
            a = index[tuple(x+y for x,y in zip(e,f))]-linear[i]-linear[j]
            k = min(i,j)
            assert a == -k*(k+1)//2
            row.append(a)
        deg.append(row)
    mats = [[[pow(z,(sgn*deg[i][j])%J,p)*(s if i==j else 1)%p
              for j in range(m)] for i in range(m)] for sgn in (1,-1)]
    # Keep evaluations at zeta and its conjugate in separate slots.
    pair = [[1]*m,[1]*m]
    rows = []
    for _ in range(m):
        rows.append(pair[0])
        pair = [[sum(a*b for a,b in zip(row,pair[1-i]))%p
                 for row in mat] for i,mat in enumerate(mats)]
    assert rank(rows,p) == m, m
    print("m",m,"J",J,"field characteristic",p,"rank",m)


if __name__ == "__main__":
    for m in range(1,33):
        check(m)
    print("PASS")
~~~

### 05 · 2026-12-31T08:46:52.325Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
m 1 J 3 field characteristic 73 rank 1
m 2 J 6 field characteristic 97 rank 2
m 3 J 10 field characteristic 241 rank 3
m 4 J 15 field characteristic 241 rank 4
m 5 J 21 field characteristic 337 rank 5
m 6 J 28 field characteristic 449 rank 6
m 7 J 36 field characteristic 577 rank 7
m 8 J 45 field characteristic 1801 rank 8
m 9 J 55 field characteristic 881 rank 9
m 10 J 66 field characteristic 2113 rank 10
m 11 J 78 field characteristic 1249 rank 11
m 12 J 91 field characteristic 6553 rank 12
m 13 J 105 field characteristic 2521 rank 13
m 14 J 120 field characteristic 4801 rank 14
m 15 J 136 field characteristic 5441 rank 15
m 16 J 153 field characteristic 3673 rank 16
m 17 J 171 field characteristic 6841 rank 17
m 18 J 190 field characteristic 3041 rank 18
m 19 J 210 field characteristic 3361 rank 19
m 20 J 231 field characteristic 3697 rank 20
m 21 J 253 field characteristic 4049 rank 21
m 22 J 276 field characteristic 13249 rank 22
m 23 J 300 field characteristic 4801 rank 23
m 24 J 325 field characteristic 13001 rank 24
m 25 J 351 field characteristic 28081 rank 25
m 26 J 378 field characteristic 12097 rank 26
m 27 J 406 field characteristic 19489 rank 27
m 28 J 435 field characteristic 6961 rank 28
m 29 J 465 field characteristic 11161 rank 29
m 30 J 496 field characteristic 7937 rank 30
m 31 J 528 field characteristic 21121 rank 31
m 32 J 561 field characteristic 22441 rank 32
PASS
~~~

### 06 · 2026-12-31T08:47:13.576Z · Remote command

~~~text
python3 pack.py 91583
~~~

Output

~~~text
91583 problems/quantum-information/PC-091583-gaussian-orbit-three-rows full solution 2026-12-31T08:47:12Z
~~~

### 07 · 2026-12-31T08:47:43.881Z · github.search_issues

~~~text
{"query":"\"PC-91583\" OR \"PC-091583\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

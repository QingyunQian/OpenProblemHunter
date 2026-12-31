# PC-14932 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014932/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the scope of the prime-order reduction and exclusion of finite-support radicals alone. Repeated the quadratic-form enumeration and lifting examples.

## Session events

### 01 · 2026-12-31T08:24:23.574Z · github.search_issues

~~~text
{"query":"\"PC-14932\" OR \"PC-014932\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:25:34.689Z · Web search

~~~text
{"type":"search","query":"planon only excitation detector perfect p modules mixed order quadratic abelian layers classification","queries":null}
~~~

### 03 · 2026-12-31T08:26:55.450Z · Web search

~~~text
{"type":"search","query":"planon Hermitian Laurent ring prime 2 Theorem 9.8 cyclic planon lattice 2026 coarse graining","queries":null}
~~~

### 04 · 2026-12-31T08:27:52.371Z · Manuscript input

[14932_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The fixed fusion data and the invariant
Fix an oriented lattice normal and a finite Abelian group $A$. The sectors are $S=\bigoplus_{i\in\mathbb Z}t^i A$ with translation $t$ shifting the layer and in-plane translations acting trivially. Work with the local homogeneous quadratic statistic $q:S\to\mathbb Q/\mathbb Z$ of [1], in additive turns. Thus $q(nx)=n^2q(x)$, its polarization $b$ is biadditive, $t$ is an isometry and $b(x,t^j y)$ vanishes for large $|j|$. The associated Hermitian pairing is
~~~

~~~text
## 2. Separate the exponents
Primary summands are orthogonal by coprime orders. Work at a prime $p$ and write $R_r=(\mathbb Z/p^r)[t^{\pm1}]$. Split the module as $U\oplus W$ where $U=R_r^d$ collects all cyclic factors of maximal exponent $p^r$ and $p^{r-1}W=0$. This is only a fusion splitting.
~~~

~~~text
## 3. Lift the prime-order reduction without division by two
It remains to treat an invertible Hermitian matrix $G$ over $R_r$. The prime-order matrix argument of [1, §9.B, Theorem 9.8] supplies an invertible Laurent change of basis making $G$ constant modulo $p$. Lift the change entrywise. It is still invertible by nilpotence. Let $C$ be the resulting invertible constant reduction over $\mathbb F_p$.
~~~

~~~text
## 4. Explicit list and realization
For $A=\bigoplus_i\mathbb Z/n_i$ enumerate the values $q(e_i)$ annihilated by both $2n_i$ and $n_i^2$, and $b(e_i,e_j)$ annihilated by $\gcd(n_i,n_j)$ for $i<j$. Extend by
~~~

### 05 · 2026-12-31T08:27:52.451Z · File input

[14932_verify.py](../trajectory/verify.py)

~~~python
"""Small exact examples of the finite and Laurent reductions."""
from itertools import product, combinations


def forms():
    group = list(product(range(4), repeat=2))

    def Q(form, x):
        a,b,c = form
        i,j = x
        return (a*i*i + 2*b*i*j + c*j*j) % 8

    def B(form, x, y):
        a,b,c = form
        i,j = x
        l,m = y
        return (a*i*l + b*(i*m+j*l) + c*j*m) % 4

    bases = [(x,y) for x,y in product(group,repeat=2)
             if (x[0]*y[1]-x[1]*y[0]) % 2]
    unseen = {(a,b,c) for a,b,c in product(range(8),range(4),range(8))
              if (a*c-b*b) % 2}
    while unseen:
        f = min(unseen)
        orbit = {(Q(f,x),B(f,x,y),Q(f,y)) for x,y in bases}
        assert orbit <= unseen
        unseen -= orbit
        zeroes = [x for x in group if not Q(f,x)]
        lagrangian = next((H for H in combinations(zeroes,4)
                           if all(((x+y)%4,(z+w)%4) in H
                                  for (x,z),(y,w) in product(H,repeat=2))), None)
        print("Representative",f,"orbit",len(orbit),"Lagrangian",lagrangian)


def laurent():
    # Every scalar unit of range at most two with odd constant and even tails
    # gives a change of basis whose norm is a Laurent Gram matrix.
    def mul(f,g):
        h = {}
        for j,x in f.items():
            for k,y in g.items():
                h[j+k] = h.get(j+k,0)+x*y
        return {i:c%8 for i,c in h.items() if c%8}

    def norm(f):
        return mul(f,{-j:x for j,x in f.items()})

    count = 0
    for a,b,c,d,e in product(range(0,8,2),range(0,8,2),range(1,8,2),
                             range(0,8,2),range(0,8,2)):
        gram = norm(dict(enumerate((a,b,c,d,e),-2)))
        for scale in (2,4):
            assert all(x%scale == 0 for j,x in gram.items() if j)
            U = {j:-x for j,x in gram.items() if j>0 and x//scale % 2}
            U[0] = 1
            gram = mul(norm(U),gram)
        assert set(gram) == {0} and gram[0]%2
        count += 1
    print("Z/8 Laurent reduction examples",count)


if __name__ == "__main__":
    forms()
    laurent()
    print("PASS")
~~~

### 06 · 2026-12-31T08:28:30.082Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Representative (0, 1, 0) orbit 24 Lagrangian ((0, 0), (0, 1), (0, 2), (0, 3))
Representative (0, 1, 1) orbit 24 Lagrangian ((0, 0), (1, 0), (2, 0), (3, 0))
Representative (1, 0, 1) orbit 12 Lagrangian None
Representative (1, 0, 3) orbit 24 Lagrangian None
Representative (1, 0, 5) orbit 12 Lagrangian None
Representative (2, 1, 2) orbit 8 Lagrangian ((0, 0), (0, 2), (2, 0), (2, 2))
Representative (2, 1, 3) orbit 12 Lagrangian None
Representative (3, 0, 3) orbit 12 Lagrangian None
Z/8 Laurent reduction examples 1024
PASS
~~~

### 07 · 2026-12-31T08:29:44.336Z · Remote command

~~~text
python3 pack.py 14932
~~~

Output

~~~text
14932 problems/condensed-matter/PC-014932-planon-mixed-exponents partial result 2026-12-31T08:29:42Z
~~~

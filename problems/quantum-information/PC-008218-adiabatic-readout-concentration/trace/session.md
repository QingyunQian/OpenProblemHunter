# PC-8218 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008218/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked unique clock ground state, controlled flips, output concentration constant and direct-readout restriction. Repeated the clock and conductance tests.

## Session events

### 01 · 2026-12-31T08:09:14.328Z · github.search_issues

~~~text
{"query":"\"PC-8218\" OR \"PC-008218\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:36:57.443Z · github.search_issues

~~~text
{"query":"\"PC-8218\" OR \"PC-008218\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T08:37:08.806Z · Web search

~~~text
{"type":"search","query":"quantum gapped ground state sampling pseudodeterminism history clock joint readout","queries":null}
~~~

### 04 · 2026-12-31T08:46:36.970Z · Manuscript input

[8218_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A bound involving only the readout wires
Let $H'=\sum h_S$ have a unique ground vector $\Omega$, gap $\Delta$, term support size at most $k$ and $\sum_{S\ni i}\|h_S\|\le J$ at every site. Consider a readout of $m$ distinct qubits in any fixed product basis. For **every** real 1-Lipschitz function $F$ of the output in Hamming distance, its diagonal operator $D$ satisfies
~~~

~~~text
## 2. A three-local efficient input path
For $m\ge 6$ use the words $w_j=1^j0^{m-j}$, $0\le j\le m$. Choose terminal probabilities
~~~

~~~text
## 3. Optimal obstruction and its scope
Let $\mu$ be any direct readout law from an output path meeting the constant gap and strength requirements. By (2),
~~~

~~~text
## 4. A consequence when only success for a relation is required
Suppose success means outputting **any** valid word of a set $C$ of minimum distance $d$, and let $p_*=\mu(C)\ge2/3$. Write $\epsilon=kJm/(2\Delta d^2)$. Every bipartition of $C$ has product of its two masses at most $\epsilon$ by (2). If every word has mass at most $p_*/2$, greedily collect words until their combined mass reaches $p_*/4$. It is at most $3p_*/4$, forcing $\epsilon\ge 3p_*^2/16$. Otherwise some word $c$ has mass above $p_*/2$ and applying the bound to $\{c\}$ versus its complement in $C$ gives
~~~

### 05 · 2026-12-31T08:46:37.104Z · File input

[8218_verify.py](../trajectory/verify.py)

~~~python
"""Exact domain-wall checks for the direct readout obstruction."""
from fractions import Fraction as Q
from itertools import product


def violations(w):
    return {i for i in range(len(w)-1) if w[i:i+2] == (0,1)}


count = 0
for m in range(6,13):
    words = [(1,)*j+(0,)*(m-j) for j in range(m+1)]
    edges = set()
    for w in product((0,1), repeat=m):
        v = violations(w)
        assert bool(v) == (w not in words)
        for i in range(m):
            if (i==0 or w[i-1]) and (i==m-1 or not w[i+1]):
                other = w[:i]+(1-w[i],)+w[i+1:]
                assert v == violations(other)
                if not v:
                    edges.add(tuple(sorted((words.index(w),words.index(other)))))
        count += 1
    assert edges == {(j-1,j) for j in range(1,m+1)}
    p = [Q(2,3)]+[Q(1,m*(m-1))]*(m-1)+[Q(1,3)-Q(1,m)]
    assert sum(p) == 1 and 1-p[0] == Q(1,3)
    survival = 1
    for j in range(1,m+1):
        stop = Q(1,m-j+2)
        assert survival*stop == Q(1,m+1)
        survival *= 1-stop
    assert survival == Q(1,m+1)
    for j in range(11):
        s = Q(j,10)
        pi = [s*x+(1-s)/(m+1) for x in p]
        assert min(pi) >= Q(1,m*m)
        for a,b in zip(pi,pi[1:]):
            assert a*b/(a+b) >= Q(1,2*m*m)
print("Domain-wall words inspected:",count)
print("All valid-sector edges, controlled rotations and 77 conductance tests passed")
print("PASS")
~~~

### 06 · 2026-12-31T08:46:54.621Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Domain-wall words inspected: 8128
All valid-sector edges, controlled rotations and 77 conductance tests passed
PASS
~~~

### 07 · 2026-12-31T08:47:14.975Z · Remote command

~~~text
python3 pack.py 8218
~~~

Output

~~~text
8218 problems/quantum-information/PC-008218-adiabatic-readout-concentration partial result 2026-12-31T08:47:13Z
~~~

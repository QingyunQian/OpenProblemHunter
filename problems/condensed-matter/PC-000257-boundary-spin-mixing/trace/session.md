# PC-257 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000257/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the difference between support conditions, special stabilizer checks and the proposed simultaneous mixing condition. Repeated the weighted spectrum and cut-mask examples.

## Session events

### 01 · 2026-12-31T06:56:48.835Z · github.search_issues

~~~text
{"query":"\"PC-257\" OR \"PC-000257\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T07:10:19.625Z · github.search_issues

~~~text
{"query":"\"PC-257\" OR \"PC-000257\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T07:12:33.543Z · Web search

~~~text
{"type":"search","query":null,"queries":["topological stabilizer entanglement entropy exact absence spurious Levin Wen random weak filters quantum double Ising nonabelian Markov gap","quantum doubles entropy planar Pauli arbitrary dimension 2604.27053"]}
~~~

### 04 · 2026-12-31T07:19:25.934Z · Manuscript input

[257_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A sufficient condition with a quantitative error
Use a bounded-degree two-dimensional cellulation with uniformly bounded face size of a sphere, with the regions far from any closing cap, or take its planar limit. Orient every edge once. Put a $|G|$-level system on each edge for any finite group $G$. Use positive weights $w_e:G\to(0,\infty)$, allowed to vary from edge to edge. The wavefunction is
~~~

~~~text
## 2. Exact boundary spectrum
For either cut, use purity to put the connected side on the left. Draw $g_{\Gamma_X}$ according to $\mu$. On the right identify boundary spin assignments under independent common right multiplications on the $b_X$ groups. Denote this orbit variable by $Y_X$. Then
~~~

~~~text
## 3. Why the rest cancels
Fix one vertex ordering for *all* cuts. Expand $H_\mu(g_{\Gamma_X})$ by the chain rule and in each term keep only earlier boundary pins at distance less than $r$. This costs at most $|\Gamma_X|\epsilon_r$. Include a zero term at every nonboundary vertex. The new term at a vertex depends on the local boundary mask in its ball, with the same underlying $\mu$ for all cuts. It does not require that the measure itself be computed inside the ball.
~~~

~~~text
## 4. Microscopic bounds and a gapped parent
For simple graphs of maximum degree $\Delta$ suppose
~~~

~~~text
## 5. A strict finite-depth class
Let the edges carrying nonconstant weights have connected components of uniformly bounded diameter on a bounded-degree lattice. Weights may be arbitrarily far from (5). The classical distribution factors over these finite clusters, so mixing is exact beyond their diameter even with pins. In particular (2) has zero error once the separation exceeds that diameter.
~~~

### 05 · 2026-12-31T07:19:26.044Z · File input

[257_verify.py](../trajectory/verify.py)

~~~python
"""S3 Schmidt blocks and local cut cancellation using integer arithmetic."""
from itertools import permutations,product
from collections import defaultdict
from fractions import Fraction as F
G=list(permutations(range(3)))
def compose(x,y):
    return tuple(x[j] for j in y)
def div(x,y):
    return compose(x,tuple(y.index(j) for j in range(3)))
assert any(compose(x,y)!=compose(y,x) for x in G for y in G)
assert 4*(F(101,100)**4-1)<1
edges=[(0,1),(2,3),(0,4),(1,4),(2,4),(3,4)]
def check(left,groups):
    right=set(range(6))-left
    matrix={}
    rows={}
    cols={}
    masses=defaultdict(int)
    for spins in product(G,repeat=5):
        labels=tuple(div(spins[i],spins[j]) for i,j in edges)
        a=tuple(labels[t] for t in sorted(left))
        b=tuple(labels[t] for t in sorted(right))
        key=tuple(tuple(div(spins[i],spins[part[0]]) for i in part)
                  for part in groups)
        assert rows.setdefault(a,key)==cols.setdefault(b,key)==key
        amp=1
        for t,x in enumerate(labels):
            amp*=101 if x==G[t] else 100
        block=matrix.setdefault(key,{})
        assert block.setdefault((a,b),amp)==amp
        masses[key]+=amp**2
    for k,block in matrix.items():
        a,b=next(iter(block))
        assert len(block)==sum(s==k for s in rows.values())*sum(s==k for s in cols.values())
        for (i,j),v in block.items():
            assert v*block[a,b]==block[i,b]*block[a,j]
        assert masses[k]==6*sum(v*v for v in block.values())
    assert len(set(masses.values()))>1
    print("cut",sorted(left),"rank-one blocks",len(matrix),"distinct masses",len(set(masses.values())))
check({0,1},[(0,1),(2,3)])
check({0,3,4},[(0,2,4)])
# For the second cut, left edges 01,14,24 and right edges 23,04,34.
def mask(cells,subset):
    return tuple(bool(cell&subset) and bool(cell&(15^subset)) for cell in cells)
for cells in product(range(1,16),repeat=3):
    seen=cells[0]|cells[1]|cells[2]
    if seen!=15:
        bal=defaultdict(int)
        for subset in range(8):
            bal[mask(cells,subset)]+=(-1)**bin(subset).count("1")
        assert not any(bal.values())
    if not (seen&1 and seen&4):
        assert sorted([mask(cells,3),mask(cells,6)])==sorted([mask(cells,2),mask(cells,7)])
print("local entropy mask identities PASS")
~~~

### 06 · 2026-12-31T07:19:34.811Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
cut [0, 1] rank-one blocks 36 distinct masses 6
cut [0, 3, 4] rank-one blocks 36 distinct masses 6
local entropy mask identities PASS
~~~

### 07 · 2026-12-31T07:20:15.932Z · Remote command

~~~text
python3 pack.py 257
~~~

Output

~~~text
257 problems/condensed-matter/PC-000257-boundary-spin-mixing full solution 2026-12-31T07:20:07Z
~~~

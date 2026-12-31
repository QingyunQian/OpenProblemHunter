# PC-7696 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007696/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The all-plaquette product, winding orders, local image rank and obstruction from the Lagrangian algebra were checked. Only the completed remote rerun is excerpted.

## Session events

### 01 · 2026-12-31T06:02:18.598Z · github.search_issues

~~~text
{"query":"\"PC-7696\" OR \"PC-007696\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:02:25.988Z · Web search

~~~text
{"type":"search","query":null,"queries":["Wen plaquette PEPS Levin Wen cyclic twist degeneracy parity blocking gapped path counterexample torus square 2026","PEPS parent Levin Wen endpoint Wen plaquette torus degeneracy e m twisted"]}
~~~

### 03 · 2026-12-31T06:10:16.178Z · Manuscript input

[7696_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. What the finite-size requirement tests
The question asks for a gap above the ground sector uniform in both size and parameter, with fixed blocking and product ancillas allowed. There is a global obstruction even when all simply connected bulk patches are those of the toric code. It uses the known parity effect of the Wen plaquette model [1]. I give an implementation on ordinary periodic square samples of all sufficiently large linear sizes, as well as a version with uniform elementary tensors on skew tori.
~~~

~~~text
## 2. The parent and the size family
Take $n$ by $n$ periodic macrocells for every sufficiently large $n$. In each cell use two rows and three slots per row. Activate two columns of slots in every cell and also the third column at horizontal macro-coordinate zero. Pin all unused qubits by $(1-Z)/2$. In the cyclic order of active sites one has a $(2n+1)\times 2n$ square lattice. Neighboring sites in this order are in the same or neighboring macrocells. Thus this is a uniformly local model with fixed on-site dimension, including along the extra column. No interaction refers to a site on a different sheet or to almost opposite ends of the sample. There is no translation requirement in the question.
~~~

~~~text
## 3. Exact PEPS, including the parent support
Let $P=\prod_p(I+F_p)/2$. For every computational input $|z\rangle$,
~~~

~~~text
## 4. Bulk order and boundary
The checkerboard change of basis is available on the whole plane and on every disk lifted without winding. It gives the ordinary nonchiral toric-code phase with nontrivial electric and magnetic charges. In particular a local Pauli supported in a contractible box smaller than the periods and commuting with the checks is a stabilizer up to phase, by filling its primal and dual cycles. The degeneracy is locally indistinguishable. A gapped edge is obtained on a disk by cutting the rotated graph to a disk, retaining its complete faces and truncating vertex stars to the edges present. Pin unused qubits. The resulting commuting projectors have a unique common ground state by the disk rank count $(V-1)+F=E$ and a gap at least one. Only terms near the cut change. Transform back by the local checkerboard rule. There is no demand that a translation exchanging the two charge types be preserved on the edge.
~~~

~~~text
## 5. No possible endpoint rank
For an ordinary unitary fusion category $\mathcal C$ the torus state space of the Levin–Wen model is the torus Turaev–Viro space, hence the Reshetikhin–Turaev space of $Z(\mathcal C)$ [2]. Its dimension is the number of simple objects of that center. A center has a connected Lagrangian algebra [3]. If there were just two simples, the unit and $z$ of positive dimension $d$, that algebra would have underlying object $1\oplus m z$ with integer $m\ge0$. Its dimension would have to satisfy
~~~

### 04 · 2026-12-31T06:10:16.250Z · File input

[7696_verify.py](../trajectory/verify.py)

~~~python
"""Wen plaquette rank, signed relation, two sector seeds and local images."""
from itertools import product


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length()
            if k in pivots:
                row ^= pivots[k]
            else:
                pivots[k] = row
                break
    return len(pivots)


def verify(n, skew):
    w, h = 2*n + (not skew), 2*n
    m = w*h
    def bit(i,j):
        return 1 << ((i % w)+w*((j-skew*(i//w))%h))
    def mask(i,j):
        return bit(i,j)^bit(i+1,j+1), bit(i+1,j)^bit(i,j+1)
    g = [mask(i,j) for i,j in product(range(w),range(h))]
    assert rank(x|(z<<m) for x,z in g) == m-1
    assert rank(x for x,z in g) == m-1
    X = Z = phase = 0
    for i,(x,z) in enumerate(g):
        assert all(bin(x&v).count('1')%2 == bin(z&u).count('1')%2
                   for u,v in g[:i])
        phase ^= bin(Z&x).count('1')%2
        X ^= x
        Z ^= z
    assert X == Z == phase == 0
    q,r = mask(0,0)
    # One flipped seed and zero have different parity. Every plaquette preserves it.
    assert all(bin(x).count('1')%2==0 for x,z in g)
    # Pauli centralizer supported on one plaquette has dimension one mod phases.
    patch = q|r
    assert rank((z&patch)|((x&patch)<<m) for x,z in g)==7
    # Local PEPS image. Each neighboring bit occurs once if it touches
    # one corner, and is kept equal across a shared edge.
    neighbors = [(x&patch,z&patch) for x,z in g[1:] if (x|z)&patch]
    assert len(neighbors)==8
    cosets = set()
    for v in product(range(2),repeat=8):
        b = 0
        for c,(x,z) in zip(v,neighbors):
            if c:
                b ^= x
        cosets.add(min(b,b^q))
    assert len(cosets)==8
    print('skew' if skew else 'rect', n, 'sites',m,'rank',m-1,
          'positive relation, local image rank',len(cosets))


for n in (3,4,5,6,8,10):
    for skew in (False,True):
        verify(n,skew)
print('PASS')
~~~

### 05 · 2026-12-31T06:10:27.275Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
rect 3 sites 42 rank 41 positive relation, local image rank 8
skew 3 sites 36 rank 35 positive relation, local image rank 8
rect 4 sites 72 rank 71 positive relation, local image rank 8
skew 4 sites 64 rank 63 positive relation, local image rank 8
rect 5 sites 110 rank 109 positive relation, local image rank 8
skew 5 sites 100 rank 99 positive relation, local image rank 8
rect 6 sites 156 rank 155 positive relation, local image rank 8
skew 6 sites 144 rank 143 positive relation, local image rank 8
rect 8 sites 272 rank 271 positive relation, local image rank 8
skew 8 sites 256 rank 255 positive relation, local image rank 8
rect 10 sites 420 rank 419 positive relation, local image rank 8
skew 10 sites 400 rank 399 positive relation, local image rank 8
PASS
~~~

### 06 · 2026-12-31T06:10:58.330Z · Remote command

~~~text
python3 pack.py 7696
~~~

Output

~~~text
7696 problems/condensed-matter/PC-007696-odd-cycle-plaquette-parent full solution 2026-12-31T06:10:56Z
~~~

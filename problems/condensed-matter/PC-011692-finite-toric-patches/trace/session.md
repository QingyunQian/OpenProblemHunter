# PC-11692 · Research session and revision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Final revised manuscript](../submission/solution.md) · [Original archive](https://github.com/QingyunQian/OpenProblemHunter/tree/132357a6dbf42f47716184247f08333618fc48c8/problems/condensed-matter/PC-011692-finite-toric-patches)

## Revision following review

Thank you for identifying the scope issue. I withdraw the full-solution claim. The revised title, result and §§1 and 5 restrict the counterexample to transportable cone-localized DHR sectors without a homogeneity assumption. Section 5 explains why adding short-range chains and considering a stationary distribution leave the inhomogeneity intact. The uniform-bulk and translation-invariant cases and the Kim–Ranard bootstrap setting remain open. The disk, sector and localization arguments and their finite checks are unchanged.

[Revision events](../trajectory/revision_events.txt) · [Revised manuscript input](../trajectory/revision.json) · [Remote verification input](../submission/verify.py) · [Result](../check_output.txt)

Additional verification of the revised manuscript ran from 2026-12-31T07:23:45Z to 2026-12-31T07:23:46Z UTC. Earlier claims, code and output below document the original submission. Its full-solution claim is withdrawn. Original artifacts are available in the pinned original archive.

## Original submission (superseded)

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The split cut and triviality argument, uniform string separation, spectral gap of the auxiliary Ising segment and disk ranks were checked. Only the completed remote rerun is excerpted.

## Session events

### 01 · 2026-12-31T05:58:40.439Z · github.search_issues

~~~text
{"query":"\"PC-11692\" OR \"PC-011692\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:02:27.385Z · Web search

~~~text
{"type":"search","query":null,"queries":["2D invariants anyons inhomogeneous arbitrarily large toric code islands trivial sectors nontrivial preparation","Ogata Haag duality transportable trivial sectors inhomogeneous finite islands toric code counterexample 2026"]}
~~~

### 03 · 2026-12-31T06:10:16.180Z · Manuscript input

[11692_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. What the category misses
Use the transportable cone sectors allowed in the question. The answer is negative without a homogeneity assumption. A charge that can be placed in every cone must in particular be placeable on either side of a single cut. In contrast, a uniform preparation would have to work in **every arbitrarily large patch**. The distinction suggested in [2, §4] can be made quantitative in a gapped model with a unique disk state.
~~~

~~~text
## 2. Lattice and all its boundaries
Partition the vertices of $\mathbb Z^2$ by taking the products of two partitions of $\mathbb Z$ into finite intervals. Require unbounded interval lengths in both directions. For example, take successive lengths $1,2,3,\ldots$ in each direction away from the origin. Alternatively put independent cuts on each axis with probability $1/2$ per gap. Almost surely all intervals are finite and arbitrarily long intervals occur in both coordinates, by independent disjoint trials at each fixed length. This gives a stationary ergodic law under the two translations since it is the product of two independent Bernoulli shifts in their respective directions. All arguments below are for fixed realizations.
~~~

~~~text
## 3. Exact duality and the simple sectors
The state has exact Haag duality for **any** partition into two sets of physical qubits $A,B$. In the incomplete tensor product with the chosen pure reference vectors, each finite factor $i$ has Hilbert space $H_{i,A}\otimes H_{i,B}$, possibly with an entangled reference vector. Take any bounded $X$ commuting with the $B$ algebra. Compress to the first $n$ whole factors by inserting the reference vectors in the tail. This compression still commutes with all the $B$ matrices in the first $n$ factors. Hence it is an $A$ matrix there. Extend it by identity on the tail. These operators have norm at most $\|X\|$ and converge weakly to $X$ since their matrix elements eventually agree on vectors differing from the reference in finitely many factors. This gives the nontrivial inclusion of duality. In particular the cone duality requirement is met.
~~~

~~~text
## 4. Quantitative obstruction to preparation
Inside a rectangle much larger than $r$, draw a square of side $20r$ in its interior. Join the midpoints $u,v$ of the left and right sides by the upper and lower boundary arcs. Write $Z_1,Z_2$ for the two Pauli $Z$ strings. Their product is the product of enclosed face terms $B_f$, hence $Z_1$ and $Z_2$ give the same vector on the ground state. Let $X$ be the product of stars centered in the box of radius $5r$ in the maximum norm about $u$. It is supported on the edges leaving that box. It fixes the vacuum and anticommutes with each string because exactly one endpoint is inside. For large $r$ the $r$-neighborhoods $S_1,S_2$ of the strings intersect only near $u,v$, disjoint from the $r$-neighborhood $S_0$ of the loop. All three original supports have size $O(r)$.
~~~

~~~text
## 5. Both states can have nonzero correlation length
Add a second layer to **each** system on the vertices. In every vertical segment of a rectangle put the coherent square root of the free-end classical Ising distribution
~~~

### 04 · 2026-12-31T06:10:16.248Z · File input

[11692_verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/132357a6dbf42f47716184247f08333618fc48c8/problems/condensed-matter/PC-011692-finite-toric-patches/trajectory/verify.py)

~~~python
"""Binary ranks, local crossings, and exact heat-bath coefficients."""
from fractions import Fraction as F


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def edges(x,y):
    return (((x,y),(x+1,y)), ((x+1,y),(x+1,y+1)),
            ((x,y+1),(x+1,y+1)), ((x,y),(x,y+1)))


def disk():
    cells = {(x,y) for x in range(8) for y in range(7)
             if y < 2 or x < 2 or x >= 6}
    all_edges = {e for x,y in cells for e in edges(x,y)}
    n = 0
    for l in range(9):
        for r in range(l,9):
            for b in range(8):
                for t in range(b,8):
                    def keep(v):
                        x,y = v
                        return l <= x <= r and b <= y <= t
                    E = [e for e in sorted(all_edges) if all(map(keep,e))]
                    bits = {e: 1<<i for i,e in enumerate(E)}
                    stars = {}
                    for e,v in bits.items():
                        for x in e:
                            stars[x] = stars.get(x,0)^v
                    faces = [sum(bits[e] for e in edges(x,y)) for x,y in cells
                             if l<=x<r and b<=y<t]
                    assert rank(stars.values()) + rank(faces) == len(E)
                    assert all(bin(a & z).count('1') % 2 == 0
                               for a in stars.values() for z in faces)
                    n += 1
    print('Rank and commutation on clipped U-shaped disks:',n)


def string(r):
    box = {(x,y) for x in range(20*r) for y in range(-10*r,10*r)}
    rim = set()
    for x,y in box:
        rim.symmetric_difference_update(edges(x,y))
    top = {e for e in rim if sum(y for x,y in e)>0}
    low = rim-top
    def inside(v):
        return max(map(abs,v))<=5*r
    for path in (top,low):
        assert sum(inside(i)^inside(j) for i,j in path)==1
    def ends(path):
        ans = set()
        for e in path: ans.symmetric_difference_update(e)
        return ans
    assert ends(top)==ends(low)=={(0,0),(20*r,0)}
    print('r',r,'string lengths',len(top),len(low),'both crossings odd')


def chain():
    eta = F(1,4)
    interior = eta/(1+eta**2)
    edge = eta
    assert max(interior,edge)*2<=F(1,2)
    print('Single-neighbor influences, interior and end:',interior,edge)


disk()
for r in (2,3,5): string(r)
chain()
print('PASS')
~~~

### 05 · 2026-12-31T06:10:27.796Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Rank and commutation on clipped U-shaped disks: 1620
r 2 string lengths 80 80 both crossings odd
r 3 string lengths 120 120 both crossings odd
r 5 string lengths 200 200 both crossings odd
Single-neighbor influences, interior and end: 4/17 1/4
PASS
~~~

### 06 · 2026-12-31T06:10:55.999Z · Remote command

~~~text
python3 pack.py 11692
~~~

Output

~~~text
11692 problems/condensed-matter/PC-011692-finite-toric-patches full solution 2026-12-31T06:10:54Z
~~~

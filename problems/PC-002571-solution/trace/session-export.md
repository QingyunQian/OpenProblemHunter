# PC-2571 · Original Codex session record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A redacted export of the original Codex work on [PC-2571](https://openrsi.foundation/openrsi-physics/commons/p/PC-002571/). This task shared a session with other problems.

[Submitted proof](../proof.md) · [Original revision](https://github.com/QingyunQian/OpenProblemHunter/tree/6227f3266f17fa31422c932f8997e3438cec86cf/problems/PC-002571-solution) · [Machine-readable export](session-export.jsonl) · [Work log](../log.md)

[Earlier activity log](activity.jsonl) · [Earlier manifest](manifest.json) · [Captured test output](../output.txt)

## Where to look

The two manuscript writes show the free-boundary influence argument and the O(n) summation for the marked connection. The intervening patch, the relative-error observation, the searches and the exact small-graph run are included.

- [Event 09](#event-09) · Multiscale bound in the paper
- [Event 15](#event-15) · Free dual connection strategy
- [Event 20](#event-20) · Exact finite checks
- [Event 24](#event-24) · First manuscript block with the free-boundary estimate
- [Event 25](#event-25) · Crosscut correction
- [Event 26](#event-26) · Relative-error observation
- [Event 27](#event-27) · Second block with the connection estimate and summation

## Reading the export

The shared turn ran from `2026-12-26T21:02:12Z` to `2026-12-26T22:36:53Z`. The sequence numbers follow the displayed order of the retained items. 7 of the 34 records carry a time from a source identified below. For the others, the two UTC values are the preceding and following clock markers in that order, using the shared turn boundaries at the ends. The interface did not expose individual times for those items. These markers do not measure the start or duration of an individual action.

The task and assistant messages retain the original Chinese. The manuscript drafts are in English. The navigation, scope notes, timing labels and event headings were added for this export. Drafts record intermediate work and may contain errors later corrected in the [proof](../proof.md).

This is a problem-specific export. Personal setup, infrastructure, unrelated work, repeated housekeeping and third-party page bodies are omitted. Web actions retain the searches, addresses and find terms available in the session. For shared queries the matching rows are excerpted. Commands are displayed as inert text with the outer shell quoting decoded. No output in a command record means the tool returned no text. Whitespace in the reader view may be normalized. The JSONL preserves the corresponding fields separately.

The first entry gives the selection goal as context. The export of the working agent starts with its opening message. Its problem input is the linked official statement. Note calls retain their original escaping alongside the corresponding structured record. The activity log gives the dated completions of checks, notes and assembly. The Git marker gives the committer time for the revision in the output.

## Clock markers

| Event | UTC | Source |
| --- | --- | --- |
| [07](#event-07) | 2026-12-26T22:04:50Z | Original activity.jsonl row 2 · GitHub issue search across all states |
| [10](#event-10) | 2026-12-26T22:06:02Z | Original activity.jsonl row 4 · primary source and follow-up |
| [20](#event-20) | 2026-12-26T22:10:24Z | Original activity.jsonl row 5 · remote CPU test |
| [21](#event-21) | 2026-12-26T22:10:30Z | Original activity.jsonl row 6 · critical topological crossings and adjacent literature |
| [28](#event-28) | 2026-12-26T22:14:40Z | Original activity.jsonl row 9 · write materials |
| [31](#event-31) | 2026-12-26T22:15:52Z | Original activity.jsonl row 10 · write materials |
| [32](#event-32) | 2026-12-26T22:16:54Z | Git committer timestamp for 6227f3266f17fa31422c932f8997e3438cec86cf |

## Event 01

**Parent task context**

Adjacent clock markers · `2026-12-26T21:02:12Z` and `2026-12-26T22:04:50Z`

**Text**

`````text
优先解决还没有人解答的题目，以Grade A和完整解答为目标
`````

Selection goal from the parent task, provided for context. The first retained agent message follows. No separate timestamp is available for the assignment.

## Event 02

**Assistant message**

Adjacent clock markers · `2026-12-26T21:02:12Z` and `2026-12-26T22:04:50Z`

**Text**

`````text
我先核对仓库规则、候选题和最新投稿记录，再按完整解答的把握筛选 […]。计算和验证都会在指定远程 CPU 服务器上进行。
`````

## Event 03

**Assistant message**

Adjacent clock markers · `2026-12-26T21:02:12Z` and `2026-12-26T22:04:50Z`

**Text**

`````text
官方模板要求保留带时间戳的研究过程。我已准备好分题记录文献检索、尝试、验证命令和输出，并在发布前从固定提交重跑检查。官方题库也已更新到新版本，会以最新记录复查。
`````

## Event 04

**Find in source**

Adjacent clock markers · `2026-12-26T21:02:12Z` and `2026-12-26T22:04:50Z`

**Action**

`````text
{
  "pattern": "boundary",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/2610.32860"
}
`````

**Display**

`````text
'boundary' in https://arxiv.org/pdf/2610.32860
`````

## Event 05

**Search**

Adjacent clock markers · `2026-12-26T21:02:12Z` and `2026-12-26T22:04:50Z`

**Action**

`````text
{
  "queries": [
    "Feng near critical Ising interface square Dobrushin general domains m delta tilted boundary absolute continuity subsequent preprint arxiv 2026",
    "chromatic roots largest K delta bipartite 2026 counterexample Sokal hexagon maximum degree"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
Feng near critical Ising interface square Dobrushin general domains m delta tilted boundary absolute continuity subsequent preprint arxiv 2026 ...
`````

## Event 06

**Open source**

Adjacent clock markers · `2026-12-26T21:02:12Z` and `2026-12-26T22:04:50Z`

**Action**

`````text
{
  "type": "openPage",
  "url": "https://arxiv.org/pdf/2610.32860"
}
`````

**Display**

`````text
https://arxiv.org/pdf/2610.32860
`````

## Event 07

**Tool excerpt**

`2026-12-26T22:04:50Z` · Original activity.jsonl row 2 · GitHub issue search across all states

**Tool**

`````text
zsh publish.sh fresh / search
`````

**Output excerpt**

`````text
2571 Mutual absolute continuity of thermal near-critical planar Ising spin interfaces in general Dobrushin domains open expert [] {}
2571 []
`````

Two corresponding catalogue and GitHub search output rows from a multi-problem check.

## Event 08

**Find in source**

Adjacent clock markers · `2026-12-26T22:04:50Z` and `2026-12-26T22:06:02Z`

**Action**

`````text
{
  "pattern": "Theorem 7.1",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/2610.32860"
}
`````

**Display**

`````text
'Theorem 7.1' in https://arxiv.org/pdf/2610.32860
`````

## Event 09

**Find in source**

Adjacent clock markers · `2026-12-26T22:04:50Z` and `2026-12-26T22:06:02Z`

**Action**

`````text
{
  "pattern": "Lemma 5.5",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/2610.32860"
}
`````

**Display**

`````text
'Lemma 5.5' in https://arxiv.org/pdf/2610.32860
`````

## Event 10

**Literature note**

`2026-12-26T22:06:02Z` · Original activity.jsonl row 4 · primary source and follow-up

**Command excerpt**

`````text
stage.py note 2571 '"'\\''\\'\\'''\\''primary source and follow-up'\\''\\'\\'''\\'' '\\''\\'\\'''\\''{\"queries\":[\"Feng near critical Ising interface square Dobrushin general domains m delta tilted boundary absolute continuity subsequent preprint arxiv 2026\"],\"sources\":[\"https://arxiv.org/pdf/2610.32860 Sections 1.5, 3, 5, 6, 7\"]}'\\''\\'\\'''\\'''\\'''"
`````

**Recorded note**

`````text
{
  "action": "primary source and follow-up",
  "completedUTC": "2026-12-26 22:06:02 UTC",
  "queries": [
    "Feng near critical Ising interface square Dobrushin general domains m delta tilted boundary absolute continuity subsequent preprint arxiv 2026"
  ],
  "sources": [
    "https://arxiv.org/pdf/2610.32860 Sections 1.5, 3, 5, 6, 7"
  ]
}
`````

## Event 11

**Problem input read by the agent**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Tool**

`````text
cat
`````

**Output excerpt**

`````text
{"id": "PC-002571", "no": 2571, "title": "Mutual absolute continuity of thermal near-critical planar Ising spin interfaces in general Dobrushin domains"
`````

Problem metadata excerpt. Full text is available from the public question linked above.

**Question excerpt**

`````text
an arc at a marked point is curved or tilted relative to the grid.
`````

**Source**

`````text
https://openrsi.foundation/openrsi-physics/commons/p/PC-002571/
`````

## Event 12

**Tool excerpt**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Tool**

`````text
ls -l *txt
`````

**Output excerpt**

`````text
ls: cannot access '*txt': No such file or directory
`````

File listing before source conversion. Host details removed.

## Event 13

**Find in source**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Action**

`````text
{
  "pattern": "Lemma 5.5",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/2610.32860"
}
`````

**Display**

`````text
'Lemma 5.5' in https://arxiv.org/pdf/2610.32860
`````

## Event 14

**Tool excerpt**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Tool**

`````text
pdftotext -layout 2571.pdf feng; grep -nE
`````

**Output excerpt**

`````text
1531:Lemma 5.5 (multiscale influence bound).
`````

One matching lemma heading from the source scan. Regular expression and other matches omitted.

## Event 15

**Assistant message**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Text**

`````text
我在检验 PC-2571 的一条新证明路线。先把有线边界的能量协方差转到自由边界的对偶图，再直接控制标记点连通概率的对数导数。关键是确认倾斜或弯曲边界附近的估计能对网格尺度保持一致。
`````

## Event 16

**Search**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Action**

`````text
{
  "queries": [
    "RSW critical planar FK Ising arbitrary topological rectangles free boundary extremal length Chelkak Duminil Copin Hongler arxiv",
    "Feng thermal Ising interfaces domains near critical curved Jordan tilted absolute continuity 2610.32860 general domains 2026"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
RSW critical planar FK Ising arbitrary topological rectangles free boundary extremal length Chelkak Duminil Copin Hongler arxiv ...
`````

## Event 17

**Find in source**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Action**

`````text
{
  "pattern": "near-critical",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/2610.11990"
}
`````

**Display**

`````text
'near-critical' in https://arxiv.org/pdf/2610.11990
`````

## Event 18

**Find in source**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Action**

`````text
{
  "pattern": "Theorem 1.1",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/1312.7785"
}
`````

**Display**

`````text
'Theorem 1.1' in https://arxiv.org/pdf/1312.7785
`````

## Event 19

**Write 2571.py**

Adjacent clock markers · `2026-12-26T22:06:02Z` and `2026-12-26T22:10:24Z`

**Command**

`````text
cat > 2571.py <<'ENDDOCUMENT'
"""Small exact algebra checks for PC-2571. No asymptotics are inferred."""
from itertools import product
from collections import Counter, defaultdict
from fractions import Fraction as F


def test(cells, t):
    # Integer primal coordinates. Dual (i,j) abbreviates (i+1/2,j+1/2).
    # Put + on exterior neighbours with i <= 0, and - on the others.
    edge = sorted({tuple(sorted((v, (v[0]+i, v[1]+j)))) for v in cells
                   for i, j in ((0,1), (1,0), (0,-1), (-1,0))})
    dual = []
    for (x,y), (u,v) in edge:
        assert u-x+v-y == 1
        dual.append(((x,y), (x-(v-y), y-(u-x))))
    nodes = sorted(set(sum(dual, ())))
    m = len(edge)
    assert len(nodes)-m+len(cells) == 1
    ends = {}
    spin = {}
    for plus in [False, True]:
        w = H = H2 = 0
        for signs in product([-1,1], repeat=len(cells)):
            s = dict(zip(cells, signs))

            def val(z):
                return s.get(z, 1 if plus or z[0] <= 0 else -1)

            en = [val(a)*val(b) for a,b in edge]
            h = sum(en)
            f = t ** ((m+h)//2)
            w += f
            H += f*h
            H2 += f*h*h
            odd = Counter(z for i,pair in enumerate(dual) if en[i]<0 for z in pair)
            marked = sorted(z for z in odd if odd[z]%2)
            assert len(marked)==(0 if plus else 2)
            assert ends.setdefault(plus,marked)==marked
        spin[plus] = w, F(H,w), F(H2,w)-F(H,w)**2

    a,b = ends[False]
    W = A = N = N2 = AN = 0
    first = defaultdict(int)
    for mask in range(1<<m):
        lab = {z:i for i,z in enumerate(nodes)}
        on = [i for i in range(m) if mask & (1<<i)]
        for i in on:
            u,v = dual[i]
            l,r = lab[u],lab[v]
            for z in lab:
                if lab[z] == l:
                    lab[z] = r
        n = len(on)
        f = 2**(n+len(set(lab.values()))) * (t-1)**(m-n)
        W += f
        N += n*f
        N2 += n*n*f
        if lab[a]==lab[b]:
            A += f
            AN += n*f
        for i in on:
            first[i] += f
    assert F(A,W)==F(spin[False][0],spin[True][0])
    assert (spin[False][1]-spin[True][1])/2 == -F(t,t-1)*(F(AN,A)-F(N,W))
    p = F(t-1,t)
    q = [F(first[i],W) for i in range(m)]
    offdiag = F(N2,W)-F(N,W)**2 - sum(x*(1-x) for x in q)
    diagonal = sum(1-(2*(1-x)/p-1)**2 for x in q)
    assert spin[True][2]==diagonal+4*offdiag/p**2
    print(len(cells),m,t,F(A,W),spin[True][2])


print("cells bonds exp(2beta) dual_connection plus_energy_variance")
for shape in [[(0,0),(1,0),(0,1)], [(0,0),(1,0),(1,1),(2,1)]]:
    for t in (2,3,5):
        test(shape,t)
print("All partition ratios, logarithmic derivatives and variances agree.")
ENDDOCUMENT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 20

**Remote verifier run**

`2026-12-26T22:10:24Z` · Original activity.jsonl row 5 · remote CPU test

**Command**

`````text
zsh publish.sh test 2571
`````

**Output**

`````text
cells bonds exp(2beta) dual_connection plus_energy_variance
3 10 2 67/157 306240/24649
3 10 3 133/853 1914120/727609
3 10 5 2269/49069 779519400/2407766761
4 13 2 2389/5404 30987200/1825201
4 13 3 5539/35019 6014985/1682209
4 13 5 712111/15359575 2078018375/4778056591
All partition ratios, logarithmic derivatives and variances agree.

`````

Exit code `0` · 2002 ms

## Event 21

**Literature note**

`2026-12-26T22:10:30Z` · Original activity.jsonl row 6 · critical topological crossings and adjacent literature

**Command excerpt**

`````text
stage.py note 2571 '"'\\''\\'\\'''\\''critical topological crossings and adjacent literature'\\''\\'\\'''\\'' '\\''\\'\\'''\\''{\"sources\":[\"https://arxiv.org/pdf/1312.7785 Theorem 1.1\",\"https://arxiv.org/pdf/2610.11990 abstract, introduction and Corollary 1.3 (context only)\",\"https://github.com/OpenRSI-Foundation/physics-commons/issues/7786\"],\"queries\":[\"critical FK Ising free extremal length rectangles\",\"thermal Ising Dobrushin all GitHub states\",\"thermal near-critical Ising curved Feng general domains 2026\"]}'\\''\\'\\'''\\'''\\'''"
`````

**Recorded note**

`````text
{
  "action": "critical topological crossings and adjacent literature",
  "completedUTC": "2026-12-26 22:10:30 UTC",
  "queries": [
    "critical FK Ising free extremal length rectangles",
    "thermal Ising Dobrushin all GitHub states",
    "thermal near-critical Ising curved Feng general domains 2026"
  ],
  "sources": [
    "https://arxiv.org/pdf/1312.7785 Theorem 1.1",
    "https://arxiv.org/pdf/2610.11990 abstract, introduction and Corollary 1.3 (context only)",
    "https://github.com/OpenRSI-Foundation/physics-commons/issues/7786"
  ]
}
`````

## Event 22

**Assistant message**

Adjacent clock markers · `2026-12-26T22:10:30Z` and `2026-12-26T22:14:40Z`

**Text**

`````text
三格凹角和四格阶梯图上的精确枚举都通过了。配分函数比值、对数导数和全正边界能量方差分别与对偶图计算吻合。接下来我会把无穷尺度证明所用的边界逼近条件写清楚，避免把有限图检验当作极限证明。
`````

## Event 23

**Find in source**

Adjacent clock markers · `2026-12-26T22:10:30Z` and `2026-12-26T22:14:40Z`

**Action**

`````text
{
  "pattern": "Theorem 1",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/1312.0533"
}
`````

**Display**

`````text
'Theorem 1' in https://arxiv.org/pdf/1312.0533
`````

## Event 24

**Write 2571.md**

Adjacent clock markers · `2026-12-26T22:10:30Z` and `2026-12-26T22:14:40Z`

**Command**

`````text
cat > 2571.md <<'ENDDOCUMENT'
Thermal spin-interface comparison at curved and tilted Dobrushin marks
---
Yes for the usual square-mesh approximations of all three domain classes. I bound the logarithmic derivative of the free dual connection between the marks by O(n) throughout a fixed thermal window and control the far energy pairs on the same free graph. These estimates give all the indicated moments and both entropy bounds, tightness and mutual absolute continuity with chordal SLE₃ for every subsequential limit.
---
The proof specifies the mesh approximation, including the bounds needed on the discrete boundary. It allows arbitrary slopes at the marks and reflex corners. It makes no uniqueness claim for the massive limit, and no uniformity claim for artificially perforated or corrugated sequences that satisfy only kernel convergence.
---
Python 3.12 with the standard library
---
- [Feng, Near-critical Ising interfaces in the thermal direction](https://arxiv.org/pdf/2610.32860), especially ``1.5, 2–6 and Lemma 7.2, for the square result, reduction, bulk estimates and multiscale influence method.
- [Chelkak, Duminil-Copin and Hongler, Crossing probabilities in topological rectangles for the critical planar FK-Ising model](https://arxiv.org/pdf/1312.7785), Theorem 1.1(i).
- [Chelkak et al., Convergence of Ising interfaces to Schramm's SLE curves](https://arxiv.org/pdf/1312.0533), Theorem 1.
- The [separate massive-SLE submission for PC-930](https://github.com/OpenRSI-Foundation/physics-commons/issues/7786) discusses the driving equation and leaves general domains open.
---
Feng isolates two geometry-dependent steps. I applied the influence estimate to two types of events in the free dual domain. For a separated arc crossing this gives a bound on its ordinary derivative and hence local free crossings on a staircase. For the rare marked connection one must preserve its probability as a factor. I checked that removing an annular part around the nearer mark gives an exterior event with comparable probability by gluing through those same crossings. For the variance I used duality on the far pairs and kept the near pairs on the spin side. The finite check enumerates every spin assignment and every free dual FK state on a reentrant corner and a staircase, comparing rational partition ratios, first derivatives and energy variances at three temperatures. The scale estimates and limit passage are analytical.
---
## Result and mesh convention

Write $`P_h`$ for the interface law at $`\beta_c+h`$ and $`t=-m/n`$. For each fixed $`u>1`$ or $`u<0`$,

```math
 \sup_n E_0[(dP_t/dP_0)^u]<\infty .
 \tag{1}
```

Both relative entropies are bounded. The laws on oriented curves modulo increasing reparametrization are tight, and every subsequential limit is equivalent to chordal $`\mathrm{SLE}_3`$ in the indicated domain, with both densities in every finite $`L^p`$, $`p\ge1`$.

Here is the precise discretization. Use lattice units, with $`D`$ enlarged by $`n`$. Take the usual simply connected mesh approximation, a disk of unit square cells with fluctuating spins at their centers. Each side has a primal interaction across it. On perimeter sides the outside spin is prescribed. Equivalent descriptions use the interior of a discrete Dobrushin domain and split the exterior spins into occurrences carrying the same prescribed values. Edges solely between fixed spins can be dropped. The graph $`G`$ made of the cell sides is the free dual graph. Mark two perimeter vertices $`x,y`$ where the outside signs switch. Use the usual local exploration with either fixed resolution of alternating faces. One may move a mark by a bounded number of steps to avoid changing sign between two occurrences of one outside spin.

To spell out the approximation used in (1), take inner lattice approximations of the rectilinear, smooth or piecewise smooth Jordan domain, with boundary steps following the smooth arcs. The following are the precise geometric requirements, allowing variations of the rounding.

* The marked disks converge to the indicated marked Jordan domain, with compact subsets of its interior eventually inside. Their diameters are $`O(n)`$. In a box of radius $`R`$, the number of edges within $`B`$ of the perimeter is at most $`C R B`$ for $`1\le B\le R`$.
* In fixed neighborhoods of the two marks, in coordinates parallel to the axes, the perimeter follows a graph $`v=f(u)`$ of slope bounded by 2, interior above, within bounded lattice error in position and order. More precisely the steps can be parametrized in order within bounded distance of the graph traversed in increasing $`u`$, allowing pauses. Coordinates can be interchanged and reflected, and centered at the discrete mark, so $`|f(0)|=O(1)`$.

These conditions apply to the standard digitizations. Indeed each regular smooth arc splits into finitely many such graph pieces by compactness, interchanging axes when necessary. For the counting bound, the part of each graph in an enlarged box can be covered by $`O(R/B)`$ boxes of radius $`O(B)`$ by dividing its horizontal projection into intervals of length $`B`$. A bounded-error lattice collar has the same estimate. In particular one can take the main connected component of cells inside the domain, rounding the boundary locally to a disk. For the inner construction with closed cells contained in the open domain, every exposed side adjoins an omitted cell meeting the complement and so lies within a bounded distance of the true boundary. Discarding other components creates no additional exposed sides. Filling holes deletes perimeter. The usual one-cell resolution of boundary contacts may be used. Equivalently, take a generic translate and the inside-center rule, removing corner contacts locally. In each smooth mark patch a column is filled above the rounded graph height up to the top of the patch, with the adjacent heights differing by a bounded amount. Compact interior paths ensure that these columns belong to the main component in a slightly smaller patch. One can take the mark nearest the prescribed point on this staircase. This also explains why no lower bound on the angles away from the marks is used. As usual, “approximate” means discretizing the given domain and its arcs. Bare kernel convergence without any control of the lattice boundary is a different hypothesis.

References to F below are to [Feng](https://arxiv.org/pdf/2610.32860). We retain the bulk results and variance reduction from F. We replace the estimates near the wired boundary in `6 and the strip argument in `7.

## 1. Free-boundary influence estimates

Use FK with cluster weight 2, edge parameter $`p`$ in $`|p-p_c|\le L/n`$, on a free subgraph of the square lattice of diameter $`O(n)`$. All constants may depend on the fixed window and geometry. Take $`n`$ large so $`p`$ stays in a compact subinterval of $`(0,1)`$. All boxes below are in sup norm. Enlarge the ambient scale in F to $`N=C_D n`$ and its window constant correspondingly. We use the following inputs uniformly up to this scale.

1. The range of the mean of an edge caused by arbitrary boundary conditions on a full box of radius $`b`$ about it is at most $`C/b`$ (F, Lemma 2.6(iii)).
2. A full annulus of fixed ratio has probability bounded below of a closed dual circuit, even with exterior and interior specified (F, (Ra), using separated dyadic annuli).
3. Four alternating arms across a bulk annulus from $`s`$ to $`b`$ have probability at most $`C(s/b)^{1+\epsilon}`$ in a full box containing the annulus and a fixed multiplicative buffer, uniformly in outside conditions (F, (Mix) and Theorem 5.1).

For an edge $`e`$ center boxes at one endpoint. Write $`a\ge1`$ for its depth, one plus the distance to the graph boundary, with $`a`$ capped at the working radius $`r`$ when estimating at scale $`r`$. In particular a box of radius a sufficiently small multiple of $`a`$ is full when $`a`$ is large. Lattice roundings and bounded scales below only change constants.

**Oscillation.** Let $`J_e(r)`$ be the interval of possible means when only the artificial cut of the graph by the box of radius $`r`$ can be wired. The original boundary stays free. For some $`0<c<1`$,

```math
 |J_e(r)|\le C a^{-1}(a/r)^c .
 \tag{2}
```

For $`r`$ comparable to $`a`$ use input 1 or the trivial bound. Otherwise couple the two extreme conditions on the cut by exploring the open cluster from the cut in the upper configuration, monotonically as in F, Lemma 2.2. Stop on completion or as soon as the exploration approaches the box of radius $`2a`$. On completion the unexplored laws coincide, since every edge from the explored cluster to its complement is closed in both and all variable boundary identifications were on the cut. On approach, the conditional means still differ by at most $`C/a`$ by the untouched bulk box or the trivial bound. The probability of approach is at most $`C(a/r)^c`$. Indeed the upper law is dominated, for actual open paths, by a **full** box with wired outer boundary, by adding missing edges, or equivalently undoing their conditioning to be closed. A path to the cut precludes a closed dual circuit at every intervening separated dyadic scale. Input 2 proves the asserted power. This argument needs no half-circuit on the graph boundary.

**Event influence.** Let $`B`$ be increasing. At the working radius $`r`$ consider either of these events.

* A threshold on the connectivity partition of the artificial cut of the radius $`r`$ box, induced using only edges in that box.
* An open crossing between two boundary arcs at distance at least $`4r`$.

Then, for some $`d>0`$,

```math
 |\operatorname{Cov}(\omega_e,1_B)|\le C w_e(r),\qquad
 w_e(r)=a^{-1}(a/r)^d .
 \tag{3}
```

Here a threshold means any increasing event of the partition. The artificial cut in the first case excludes vertices where the graph simply ends before the cut.

To prove this, let $`U_s`$ denote nondetermination of $`B`$ given the states outside the edge set cut out by the box of dyadic radius $`s`$ about $`e`$. Use F, Lemma 5.5 with boxes intersected with our graph, just as in its `6.3. Up to constants the covariance is bounded by

```math
 |J_e(r')|\,\phi(B)+
 C\sum_{1\le s\le r'} |J_e(s/2)|\,\phi(B\cap U_s),
 \tag{4}
```

where $`r'`$ is dyadic comparable to $`r/8`$ and we use 1 as the bound at the first scale. Indeed telescope the conditional probabilities of $`B`$ with respect to the decreasing exterior sigma-fields, starting with all edges. The increment has conditional mean zero given the next field, vanishes off nondetermination and has absolute mean there bounded in integral by twice $`\phi(B\cap U_s)`$. The conditional mean of $`\omega_e`$ on the preceding field ranges over the indicated interval. The free original boundary is essential for using (2).

On $`B\cap U_s`$, closing the small box destroys a connection. A witnessing open path passes through that box and goes to distance at least $`r`$ in at least one direction. In the first case use two cut vertices connected before but disconnected after closure. In the second, the arc separation suffices. Thus a one-arm bound from $`C\max(a,s)`$ to order $`r`$ gives a factor $`C(\max(a,s)/r)^c`$, by full-box domination as above. Furthermore for $`s\ll a`$ there are four alternating arms from order $`s`$ to a small multiple of $`a`$. Indeed the two ends of the destroyed connection are outside that bulk box, and its initial and terminal pieces belong to distinct open clusters in the annulus, forcing the two separating dual arms (F, proof of Lemma 5.6). For a crossing, both ends are on the graph boundary. Condition outside a buffered bulk box and apply input 3. The one-arm event used above is exterior to this buffer, so the factors multiply. We have proved

```math
 \phi(B\cap U_s)\le
 C\min(1,(s/a)^{1+\epsilon})(\max(a,s)/r)^c .
```

Using (2) in (4), scales below $`a`$ sum to $`C a^{-1}(a/r)^c`$ by the strictly positive $`\epsilon`$. Larger scales contribute at most that much each. Absorb $`1+\log(r/a)`$ by taking $`d=c/2`$. This proves (3).

## 2. Connecting the marks without a strip identity

We need two consequences of these estimates. For separated arc crossings of a free quad of diameter $`O(h)`$ with arc distance $`\gtrsim h`$ and at most $`ChB`$ edges of depth below $`B\le h`$, (3) gives

```math
 \left|\frac{d}{dp}\phi_p(B_{\rm cross})\right|
 =\frac{\sum_e\operatorname{Cov}_p(\omega_e,1_{B_{\rm cross}})}{p(1-p)}
 \le Ch .
 \tag{5}
```

Indeed take $`r`$ a small fixed multiple of $`h`$. A dyadic depth $`b\le r`$ contributes at most $`Ch(b/r)^d`$ and the deeper edges contribute $`O(h)`$. The identity follows by differentiating the FK weights.

**Local separators.** In the coordinates at a mark $`x`$, for every large enough $`h\le\eta n`$ there is an increasing event of probability bounded below producing an open connected set in

```math
 \{h/2\le \|z-x\|_\infty\le12h\}
```

separating the mark from outside that box in the disk. It contains a left-right crossing of $`[-3h,3h]\times[6h,8h]`$ trimmed if necessary as described below. Here and below $`\eta>0`$ can be decreased by any fixed factor.

For clarity take the horizontal rectangle **with sides at $`\pm(5/2)h`$**, so its entire bottom is strictly above the graph, and use this width for the stated crossing. On each of the two vertical strips $`h\le \pm u\le2h`$, take a top-to-bottom crossing from height $`10h`$ to the actual free perimeter. To construct each quad, descend on its two side columns until the first contact with the perimeter, joining those contacts by the perimeter subarc in this patch. The arc lies in the strip enlarged by $`O(1)`$ by the order assumption. These cuts and the top close a topological rectangle. All columns in the middle half supply disjoint paths of length $`O(h)`$ down to the bottom arc, by stopping at the first hit. Thus its discrete extremal length is bounded, by a unit current divided between these paths, or Cauchy–Schwarz in the extremal-length definition. The counting condition for (5) follows from the graph and the three straight cuts. At criticality the crossing probability is bounded below under free boundary by [Chelkak, Duminil-Copin and Hongler, Theorem 1.1(i)](https://arxiv.org/pdf/1312.7785). By (5) this persists in our window if $`\eta`$ is small enough, since the loss is at most $`CLh/n`$. In the full domain the probability is at least the free-quad value. The horizontal crossing has the usual near-critical rectangle bound (F, Theorem 2.B). FKG and planarity join the three crossings. A subpath is a crosscut between perimeter pieces on opposite sides of the mark. Together with the intervening perimeter it encloses the mark side inside the stated box. In particular every path from the mark to the exterior meets the connected set. This argument concerns paths inside the closed disk, so running along the perimeter cannot bypass a crosscut endpoint.
ENDDOCUMENT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 25

**Patch to 2571.md**

Adjacent clock markers · `2026-12-26T22:10:30Z` and `2026-12-26T22:14:40Z`

**File**

`````text
2571.md
`````

**Diff**

`````text
@@ -109,3 +109,3 @@

-separating the mark from outside that box in the disk. It contains a left-right crossing of $`[-3h,3h]\times[6h,8h]`$ trimmed if necessary as described below. Here and below $`\eta>0`$ can be decreased by any fixed factor.
+separating the mark from outside that box in the disk. It contains a left-right crossing of $`[-5h/2,5h/2]\times[6h,8h]`$. Here and below $`\eta>0`$ can be decreased by any fixed factor.

`````

## Event 26

**Assistant message**

Adjacent clock markers · `2026-12-26T22:10:30Z` and `2026-12-26T22:14:40Z`

**Text**

`````text
PC-2571 的关键比较已经补上。局部穿越概率只需在临界点使用已有的四边形定理，再用导数估计延伸到近临界窗口。对两个标记点之间的稀有连通事件，我会单独证明相对误差界，保留事件概率这个因子。
`````

## Event 27

**Append to 2571.md**

Adjacent clock markers · `2026-12-26T22:10:30Z` and `2026-12-26T22:14:40Z`

**Command**

`````text
cat >> 2571.md <<'ENDDOCUMENT'

The same separation holds from every vertex within $`h/10`$ of the mark. A downward segment to its first perimeter hit stays within $`h/2`$ by the slope bound, and lands on the intervening perimeter arc. Two such separators at fixed-ratio scales can be required to be connected with probability bounded below. Include a vertical crossing of a central rectangle of half-width $`h_{\rm small}/4`$, from height $`5h_{\rm small}`$ to $`9h_{\rm large}`$. It lies inside and meets the horizontal crossings of both. FKG applies throughout.

**A comparable exterior event.** Let $`A=\{x\leftrightarrow y\}`$ in $`G`$. For an edge $`e`$ put $`R`$ equal to the smaller distance to the two marks, capped at $`\kappa n`$. Choose $`\kappa`$ so small that the two mark patches out to $`1000\kappa n`$ are disjoint and all separator scales used there are admissible. For $`R`$ above a fixed constant we claim there is an increasing event $`A^+`$ with

```math
 A\subset A^+,\qquad
 \phi(A^+)\le C\phi(A),\qquad
 A^+\text{ determined outside the box of radius }R/4\text{ at }e .
 \tag{6}
```

If the distance is uncapped and $`x`$ is nearer, require just an arm from $`x`$ to the boundary of its radius $`R/4`$ box and one from $`y`$ to the boundary of the radius $`4R`$ box about $`x`$, stopped at first hit. This is exterior as required. Separators about $`x`$ at scales $`R/100`$ and $`50R`$ together with their connecting crossing join the arms. By FKG this proves (6). At the cap require arms to radius $`R/4`$ about each of their own marks. Use two separators of scale $`R/100`$ and join their horizontal crossings through the interior. To justify the latter uniform probability, from each horizontal crossing use the central vertical rectangle up to height $`10R/100`$. Their upper parts now have fixed positive width and distance to the boundary after rescaling. A compact polygonal path in $`D`$ joins the two interior locations. A fixed finite chain of overlapping rectangles inside the domain, with longitudinal crossings and transverse crossings in the overlaps, supplies the joining event by F, Theorem 2.B and FKG. The patches may use axes fixed at the continuum marks. For large $`n`$ the same chain works by compact containment, using overlaps of positive width. This proves (6) at the cap.

**Relative influence.** Take $`r`$ comparable to $`R/16`$. For the marked connection we obtain

```math
 0\le\operatorname{Cov}(\omega_e,1_A)\le C\,\phi(A)\, w_e(r).
 \tag{7}
```

To see the extra factor, use (4) for $`A`$. For $`s\ll a`$ the same pivotal four arms are necessary as in (3), as both marks are far away. They are in a buffered box well inside radius $`R/4`$. Conditional on the exterior in (6), input 3 remains uniform by the domain Markov property. Hence

```math
 \phi(A\cap U_s)\le C\phi(A^+)\min(1,(s/a)^{1+\epsilon}).
```

One also needs the large-scale decay in (3). The open path witnessing $`A\cap U_s`$ reaches from the small box to distance $`r`$ before leaving the unconditioned region. Even conditional on the exterior in (6) its one-arm bound still follows by dominating with a full box wired at radius $`R/4`$. The graph's perimeter inside that box remains free. For the product with the four-arm bound, condition further outside the smaller bulk buffer as before. Thus the estimate just displayed gains the factor $`C(\max(a,s)/r)^c`$, and the same summation proves (7). At bounded $`R`$ just use the bound $`\phi(A)`$.

In a dyadic shell $`R\asymp H`$ about a mark the sum of $`w_e(r)`$ is $`O(H)`$. Indeed at depth $`b<r`$ there are $`O(Hb)`$ edges in a dyadic band, and there are $`O(H^2)`$ deeper edges. Sum in $`H`$ and count the capped part once using the global boundary bound. Consequently

```math
 \left|\frac{d}{dp}\log\phi_p(A)\right|
 = \frac{\sum_e\operatorname{Cov}_p(\omega_e,1_A)}
 {p(1-p)\phi_p(A)}\le Cn .
 \tag{8}
```

No estimate of the endpoint one-arm exponent was used.

## 3. Returning to the spin graph

Write $`H=\sum_e\sigma_i\sigma_j`$ over the interactions and $`Z^+,Z^{\rm Dob}`$ for the two partition functions. Put $`p_0=1-e^{-2\beta}`$ and $`p^*/(1-p^*)=2(1-p_0)/p_0`$. Both parameters lie in windows of the required type whenever $`|\beta-\beta_c|\le M/n`$, for fixed $`M`$. We have

```math
 \ell(\beta)=\log (Z^{\rm Dob}/Z^+)=\log\phi^{\rm free}_{G,p^*}(A).
 \tag{9}
```

Indeed the disagreeing interactions form a subgraph of the cell sides with odd vertices precisely $`x,y`$, or none for all plus. Conversely the parity conditions integrate to spins, uniquely since the outside signs are fixed. For example take one vertex for the exterior of the cell disk in the plane dual of $`G`$, use the prescribed sign on each edge into this vertex, and integrate products along paths. The adjusted products around all faces are one by parity, which gives path independence. The weights apart from a common factor are $`(e^{-2\beta})^{\#\text{disagreements}}`$. Taking the ratio gives the high-temperature expansion for the free dual two-spin function at $`\tanh\beta^*=e^{-2\beta}`$, equal to the free FK connection. This proves (9) even when two fixed neighbors coincide. By (8) and bounded $`dp^*/d\beta`$,

```math
 \sup_{|\beta-\beta_c|\le M/n}|\ell(\beta)-\ell(\beta_c)|\le C_M .
 \tag{10}
```

For distinct interactions all-plus energy covariance is $`4/p_0^2`$ times wired primal FK bond covariance (F, Lemma 2.1). Wiring the exterior gives exactly the plane dual of $`G`$, allowing parallel edges. Complementation of dual bonds converts this covariance into the free bond covariance on $`G`$ at $`p^*`$ by planar FK duality. Thus it suffices to sum far pairs on a free graph.

For $`e,f`$ with distance $`\rho`$ large, take disjoint radius $`r=\lfloor\rho/4\rfloor`$ boxes. Expose the edges in the first. The conditional mean of $`\omega_f`$ is an increasing function of the connectivity partition on the first artificial cut, and by (2) on the second box its range is at most $`C w_f(r)`$. Integrate its level sets using (3), as in F, Proposition 6.4. This proves

```math
 0\le\operatorname{Cov}(\omega_e,\omega_f)\le C w_e(r)w_f(r).
 \tag{11}
```

No wiring of the perimeter of $`G`$ enters either factor.

Set $`d_e`$ equal to the distance from the primal edge midpoint to the fixed spins, $`r_e=\lfloor d_e/3\rfloor`$. Depth on $`G`$ agrees with $`1+d_e`$ within fixed factors. At each dyadic separation $`\rho\asymp S`$ and fixed $`e`$, $`\sum_f w_f(r)\le CS`$ by the local counting bound as after (7). Far pairs $`|f-e|>r_e`$ have $`1+d_e\le CS`$. Summing $`w_e(r)`$ over this range costs $`O(n)`$ by the global counting bound, again summing dyadic depths. Hence summation of (11) for far pairs costs $`O(\sum_S nS)=O(n^2)`$, including bounded separations by the trivial bound.

Write $`\chi_\beta(e;r)`$ for the sum of infinite-volume spin energy covariances with $`e`$ up to Euclidean midpoint distance $`r`$, including itself. Put $`X=\sum_e\chi_\beta(e;r_e)`$. For near pairs use F, Theorem 5.11 in the original all-plus spin graph. When $`r_e`$ is large its required disk of radius $`2r_e`$ is inside by definition, and bounded radii cost $`O(1)`$ per edge. This and the far-pair sum prove

```math
 \operatorname{Var}^+_\beta H\le X+Cn^2.
 \tag{12}
```

## 4. Cancellation, likelihoods and limits

Here are details of applying the remaining results of F to this geometry. For the explored path $`g`$ set

```math
 \Pi(g)=1+n^{-2}\sum_e \log^+
 \frac{d_e}{1\vee\operatorname{dist}(\operatorname{mid}(e),g)} .
```

Use lattice coordinates for the path.

* For either turning rule the explored spin values are read off from the path, with pins on its two sides of opposite signs. In the ambiguous case inspect first the forward corner corresponding to the preferred turn as in F `1.2, interchanging the two signs and sides for the reverse rule. Boundary corners supply prescribed values. Resolve a double visit by the two disjoint local strands. In the disk this yields a crosscut with one constant boundary sign on each side, including the original perimeter there. An uninspected component cannot cross it, since every crossed edge has both its endpoints pinned. All pins inspected by the exploration lie within bounded distance of the path. Thus conditional on the path each remaining component has constant boundary condition, with independent components, exactly the property used in F `2.3.
* F, Proposition 5.12 now gives $`\operatorname{Var}_\beta(H\mid g)\ge X-Cn^2\Pi(g)`$. Explicitly retain only pairs within one third of the distance to the nearest pin in the slit components, dropping bounded radii and using nonnegative covariances after spin flip. The local comparison of F, Theorem 5.11 costs $`O(1)`$ per retained central edge. F, Corollary 5.8 bounds the missing infinite-volume shells by a constant times one plus the displayed positive logarithm per edge. The proof uses no shape assumption on the slit components.
* For each fixed $`\lambda>0`$, $`E_\beta e^{\lambda\Pi}\le C_{\lambda,M}`$ uniformly in this window by the proof of F, Proposition 4.1. In detail, Lemma 4.2 uses disjoint interior annuli up to a small multiple of the minimum of distance to the boundary and to the other selected edges. A monochromatic nearest-neighbor circuit there excludes the interface from its interior. The conditional lower bound via RSW in those annuli is unchanged. In the binomial-moment summation in Lemma 4.3 the edges lie in a box of side $`Cn`$, $`d_e\le Cn`$, and there are $`O(b^2)`$ lattice edges in a radius $`b\ge1`$ disk. These are the same counting bounds up to constants. Equivalently enlarge the containing square and use its side in the numerical upper bounds of that proof, keeping the actual $`d_e`$ in the annulus estimate. This gives the bound $`(C2^{-k\epsilon_0} n^2)^j`$ for the expected binomial moment of order $`j`$ at level $`k`$ of F (19), with some $`\epsilon_0>0`$. The exponential-moment summation there only changes by fixed factors since the levels vanish for $`2^{k-1}>Cn`$ and their normalized counts are bounded.

For completeness put $`f_g(h)=\log P_h(g)`$. Its second derivative is the conditional variance of $`H`$ minus the full Dobrushin variance. By (9), (12) and the preceding conditional bound,

```math
 (f_g(h)+\ell(\beta_c+h))''\ge -Cn^2\Pi(g).
```

Take $`M>|m|\max(1,|u|)`$. Adding $`Cn^2\Pi(g)h^2/2`$ gives a convex function, whose value at $`ut`$ is at least the extrapolation through $`0,t`$ when $`u>1`$ or $`u<0`$. Using (10) yields

```math
 u f_g(t)+(1-u) f_g(0)-f_g(ut)
 \le C_u+C u(u-1)m^2\Pi(g)/2.
```

Exponentiate and average under $`P_{ut}`$ to get (1). The finitely many small meshes have common finite support, so they do not affect boundedness. Jensen under $`P_t`$ with $`u>1`$ and under $`P_0`$ with $`u<0`$ gives the two relative entropy bounds.

By [Chelkak et al., Theorem 1](https://arxiv.org/pdf/1312.0533), the critical laws converge to chordal $`\mathrm{SLE}_3`$ in the marked domain. The equivalent local drawings change the uniform metric modulo increasing reparametrization by $`O(1/n)`$. Hölder with (1) transfers tightness. For any $`q>1`$ the reverse moment under $`P_t`$ is precisely the moment of order $`1-q`$ under $`P_0`$. Pass both Hölder bounds for bounded continuous test functions to a subsequence and apply $`L^q`$ duality as in F, Lemma 3.5. This proves both absolute continuities and the claimed integrability, without identifying a unique massive law.

The [finite check](check.py) tests (9), its differentiated form, and the variance conversion including diagonal terms by exact enumeration. No asymptotic estimate relies on enumeration.
ENDDOCUMENT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 28

**Command and response**

`2026-12-26T22:14:40Z` · Original activity.jsonl row 9 · write materials

**Command**

`````text
zsh publish.sh fresh 2571 && zsh publish.sh search 2571 && zsh publish.sh ready 2571
`````

**Output**

`````text
ba320414a96e25ffed214af700ba73ce7919221e
2571 Mutual absolute continuity of thermal near-critical planar Ising spin interfaces in general Dobrushin domains open expert [] {}
2571 []
checked attribution, local links, trace and math blocks
OK {'tool_result': 6, 'note': 3, 'tool_call': 1}
[PC-2571] Solution: Thermal spin-interface comparison at curved and tilted Dobrushin marks
`````

Exit code `0` · 52168 ms

## Event 29

**Tool excerpt**

Adjacent clock markers · `2026-12-26T22:14:40Z` and `2026-12-26T22:15:52Z`

**Tool**

`````text
grep -nE
`````

**Output excerpt**

`````text
bash: command substitution: line 2: syntax error: unexpected end of file
`````

Quotation error in a manuscript formatting check. The next call repairs section references.

## Event 30

**Tool excerpt**

Adjacent clock markers · `2026-12-26T22:14:40Z` and `2026-12-26T22:15:52Z`

**Tool**

`````text
sed -i -E / grep -n
`````

**Output excerpt**

`````text
72:To prove this, let $`U_s`$ denote nondetermination of $`B`$ given the states outside the edge set cut out by the box of dyadic radius $`s`$ about $`e`$. Use F, Lemma 5.5 with boxes intersected with our graph, just as in its Section 6.3. Up to constants the covariance is bounded by
`````

Section reference edit. One output line with the argument from the draft is retained.

## Event 31

**Tool excerpt**

`2026-12-26T22:15:52Z` · Original activity.jsonl row 10 · write materials

**Tool**

`````text
zsh publish.sh ready 2571 && zsh publish.sh search 2571 && zsh publish.sh fresh 2571
`````

**Output excerpt**

`````text
checked attribution, local links, trace and math blocks
OK {'tool_result': 6, 'note': 4, 'tool_call': 1}
[PC-2571] Solution: Thermal spin-interface comparison at curved and tilted Dobrushin marks
2571 []
c786e704e986f8486057fb0046c9f7866a7b9191
2571 Mutual absolute continuity of thermal near-critical planar Ising spin interfaces in general Dobrushin domains open expert [] {}
`````

The draft was checked again after the edit. Transfer setup removed.

## Event 32

**Tool excerpt**

`2026-12-26T22:16:54Z` · Git committer timestamp for 6227f3266f17fa31422c932f8997e3438cec86cf

**Tool**

`````text
zsh publish.sh replay 2571
`````

**Output excerpt**

`````text
6227f3266f17fa31422c932f8997e3438cec86cf
OK {'tool_result': 6, 'note': 4, 'tool_call': 1}
`````

Revision and validation output excerpt from the run that replayed the materials before publication.

## Event 33

**Filing and readback**

Adjacent clock markers · `2026-12-26T22:16:54Z` and `2026-12-26T22:36:53Z`

**Command**

`````text
gh api repos/QingyunQian/OpenProblemHunter/commits/6227f3266f17fa31422c932f8997e3438cec86cf --jq .sha && zsh publish.sh post 2571 && zsh publish.sh read 2571
`````

**Output**

`````text
6227f3266f17fa31422c932f8997e3438cec86cf
https://github.com/OpenRSI-Foundation/physics-commons/issues/9872
https://github.com/OpenRSI-Foundation/physics-commons/issues/9872 open [PC-2571] Solution: Thermal spin-interface comparison at curved and tilted Dobrushin marks Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
`````

Exit code `0` · 4999 ms

## Event 34

**Assistant message**

Adjacent clock markers · `2026-12-26T22:16:54Z` and `2026-12-26T22:36:53Z`

**Text**

`````text
[PC-2571 的解答](https://github.com/OpenRSI-Foundation/physics-commons/issues/9872)已发布并回读核对。证明覆盖通常的方格网逼近，包括弯曲和倾斜的标记弧。
`````

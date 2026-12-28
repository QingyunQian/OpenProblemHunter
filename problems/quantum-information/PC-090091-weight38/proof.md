# Excluding weight 38 for the frozen BB_1080_4 instance

This strengthens the lower endpoint of [#11113](https://github.com/OpenRSI-Foundation/physics-commons/issues/11113) by two. The upper endpoint uses the previous witnesses. The full claim is
$$
40\le d_X=d_Z=d\le48 .
$$

## Fixed inputs and search invariant

Use the matrix coordinates of [PC-90091](https://openrsi.foundation/openrsi-physics/commons/p/PC-090091/). In $G=\mathbb Z_{18}\times\mathbb Z_{30}$ let
$$
 a=((15,0),(0,13),(0,14)),\quad b=((0,23),(9,0),(17,0)).
$$
The two halves of the 1,080 qubits are $U,V$. Each X row at $g$ has the six positions $U_{g+a_i}, V_{g+b_i}$ and each Z row has $U_{g-b_i},V_{g-a_i}$, in that order. The [fixed input audit of Yu and Qian](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound/verify_all.py) builds the matrices and compares their frozen digests. The ranks are 538, the checks commute, each column has weight three in each matrix, and distinct same-type rows meet in at most one point. Inversion in $G$ and exchange of halves interchange the two check systems. The weight-48 X witness and its dual have zero opposite syndrome and raise their respective same-type ranks to 539. A nontrivial mixed logical always has a nontrivial pure component. This verifies the upper endpoint and symmetry.

Assume a nontrivial X logical of weight at most 38 exists. Choose one minimizing $(|L|,|L\cap U|)$ lexicographically. The second-half-only Z kernel splits into three length-180 sectors, by first coordinate modulo three. Each has nullity 12 and minimum weight 66 by complete enumeration in the input audit. Hence $L$ contains a first-half point.

We use the [translation and branching argument](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound/proof.md) and the [two-row stabilizer and partition tests](https://github.com/QingyunQian/OpenProblemHunter/blob/5a5fb3ad753d6f0048ee0d43c17daabb2fdb30a7/problems/quantum-information/PC-090091-weight36/proof.md) with cap 38. For clarity the search maintains a selected subset $S$ and a free set $F$. On a possible path to the chosen translate we have $S\subseteq L\subseteq S\cup F$.

* For each selected U point consider the other occupied slots on its three incident Z rows, taking the maximum slot index or zero for none in each row. Translate a lexicographic maximizer in row order $1,2,0$ to point zero. Branch on its three rows in that order, trying descending free slots and forbidding prior siblings. These rows share only the root. This fixes its three digits. If another point exceeds that score, or a pair would already exceed its first digit, that choice cannot be part of this translated minimizer.
* A single X row cannot contain four selected points or three with at least two from U. Toggling the row would improve the pair of costs. Likewise the symmetric difference of two overlapping X rows has size ten. More than five selected there is impossible. At exactly five, selecting more than half its U points is impossible too. This reasoning uses monotone lower bounds on the final overlaps.
* At a nonempty closed support, meaning zero Z syndrome, an optimal completion is possible only if it is already a logical. Otherwise the closed subset is a stabilizer and deleting it from the completion gives a lighter logical. The audit constructs a basis of four representatives for the Z kernel of the X checks modulo the Z stabilizers. Orthogonality to these four and to all Z rows is equivalent to membership in the X row span, by taking the orthogonal complement of the entire kernel. At an odd Z row any completion must use at least one free site of that row. Branching on its largest free slot used in $L$ preserves the invariant.
* After the first three splits the new ordering selects the odd row minimizing $2|r\cap F|-3h(r)$, where $h(r)$ counts incidences of the free candidates with other odd Z rows. Ties use row order. This changes search order only. Every split still covers all choices for the largest used free slot. The proof reader recomputes this order from the incidence lists.

## A stronger bound on the cost of repairs

Pack odd Z rows greedily, with disjoint nonempty free sets $C_r=r\cap F$. An odd row with no free site is impossible. For the packing $P$ put
$$
 R=\bigcup_{r\in P}C_r,\qquad e=38-|S|-|P|.
$$
At most $e$ new sites are available outside $R$. Negative $e$ is impossible. An even Z row $x$ with $x\cap R=\{q\}$ is called private to $q$. Its owner is the unique $r$ with $q\in C_r$. If $q$ is selected, parity at $x$ requires an additional site outside $R$, even if multiple candidates from $C_r$ are selected.

Here is the change from #11113. Define the set of owners
$$
 P_*=\{r\in P:\text{every }q\in C_r\text{ has at least one private row}\}.
$$
Keep the original packing, its union $R$ and the full budget subtraction $|P|$. In the following charge test count only demands and capacities from $P_*$. An owner outside $P_*$ can still cost repairs, but the lower bound discards **all** its demands. This permits a simultaneous reduction in how many demands a repair can serve.

Mark one actual completion point per owner in $P_*$. Every private row of a marked point is a required row. At an outside candidate $j\in F\setminus R$ let $c(j)$ count the distinct owners in $P_*$ of private rows through $j$. At most $c(j)$ required rows can be repaired there. Two distinct required rows with the same owner would both contain its one marked point and $j$, violating pair uniqueness.

Give each private row of an active owner charge
$$
 a_x=\frac{6}{\max\{c(j):j\in x\cap(F\setminus R)\}}.
$$
An empty maximum means infinite charge. For any required row, assign one of its actual outside repairs. A site $j$ assigned any rows has $1\le c(j)\le3$ and pays at most $c(j)\cdot6/c(j)=6$. Thus a necessary condition is
$$
 \sum_{r\in P_*}\min_{q\in C_r}
        \sum_{x\ {\rm private\ to}\ q} a_x\le6e.
$$
All finite charges are integers. The reader uses $6\cdot39$ for an impossible repair, strictly over the budget. It first computes the minimum count of private rows per owner, also testing the old count bound of at most $3e$ overall and $e$ per marked point. It then counts distinct active owners through each potential repair. A site other than $q$ on a row private to $q$ is automatically outside $R$. The producer and reader implement this test separately in [active.patch](active.patch) and [patch38.py](patch38.py).

## Combining the certificates

Each node has one preorder bit for split or leaf. The checking program reconstructs the state, children and any proof of exclusion itself. It rejects invalid splits and unjustified leaves, truncation, extraneous bytes and bad padding. A nontrivial logical at any closed leaf fails the exclusion.

Depth starts at one. On entry at depth eight assign consecutive indices from zero before consuming a bit. Part $i$ owns precisely indices equal to $i$ modulo 384. Every part replays the upper tree. Its bits, restricted to depths one through seven, are compared exactly in all replays. Equal bits and deterministic ordered child lists give identical frontier indices by induction. Each descent restores the state on return. Thus every subtree below the common upper tree is covered exactly once. Replay the common upper bits alone with an extra empty residue class to count the duplicates, then subtract 383 copies of those counts.


## Replay result

The [records](result.txt) give one row for each part before deduplication. The 384 files have 1,335,132,737 bytes in total. There are 10,681,060,568 node visits including duplicate prefixes. The common upper tree has 4,650 decisions, 4,539 of which are splits, with 11,348 depth-eight subtrees. After removing its duplicate visits the reader counts the following mutually exclusive outcomes.

| Reader decision | Nodes |
|---|---:|
| Split | 2,771,780,086 |
| Root symmetry | 228,845,812 |
| Odd row with no candidate | 70,038,804 |
| Packing or unweighted demand | 2,211,702,163 |
| Two-row improvement | 109,340,831 |
| Weighted demand | 5,287,571,728 |
| Zero syndrome, trivial class | 194 |
| Zero syndrome, nontrivial class | 0 |
| **Total** | **10,679,279,618** |

These are counts of visits under the reduction, not counts of inequivalent codewords. The producer records 179 zero-syndrome terminations. It can return early on an improving stabilizer pair, whereas the reader checks closure first in its leaf routine. As an extra check, [instrumentation](closures.py) reproduced the exact seven affected tree files. For the [15 extra visits](closures.txt) it checked zero Z syndrome, membership in the X row span by binary elimination and strict lexicographic improvement by the recorded pair. Either reason suffices. Acceptance uses the reader alone.

There is no path to a minimizing logical through weight 38. Summing the Z checks gives the all-ones vector since the columns have degree three. Hence every X logical has even weight, excluding 39 as well. By the duality and witnesses above,
$$
40\le d_X=d_Z=d\le48,\qquad d\in\{40,42,44,46,48\}.
$$
This computer-assisted bound leaves the exact minimum open.

# Checking the frozen BB_1080_4 instance through weight 40

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This extends [the weight-38 exclusion](https://github.com/OpenRSI-Foundation/physics-commons/issues/12134). The changes are the priority-dependent charge in (1) and a deeper partition of the search tree. The earlier upper witnesses are unchanged.

## Fixed inputs and search invariant

Use the matrix coordinates of [PC-90091](https://openrsi.foundation/openrsi-physics/commons/p/PC-090091/). In $G=\mathbb Z_{18}\times\mathbb Z_{30}$ let
$$
 a=((15,0),(0,13),(0,14)),\quad b=((0,23),(9,0),(17,0)).
$$
The two halves of the 1,080 qubits are $U,V$. Each X row at $g$ has the six positions $U_{g+a_i}, V_{g+b_i}$ and each Z row has $U_{g-b_i},V_{g-a_i}$, in that order. The [fixed input audit of Yu and Qian](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound/verify_all.py) builds the matrices and compares their frozen digests. The ranks are 538, the checks commute, each column has weight three in each matrix, and distinct same-type rows meet in at most one point. Inversion in $G$ and exchange of halves interchange the two check systems. The weight-48 X witness and its dual have zero opposite syndrome and raise their respective same-type ranks to 539. A nontrivial mixed logical always has a nontrivial pure component. This verifies the upper endpoint and symmetry.

Assume a nontrivial X logical of weight at most 40 exists. Choose one minimizing $(|L|,|L\cap U|)$ lexicographically. The second-half-only Z kernel splits into three length-180 sectors, by first coordinate modulo three. Each has nullity 12 and minimum weight 66 by complete enumeration in the input audit. Hence $L$ contains a first-half point.

We use the [translation and branching argument](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound/proof.md) and the [two-row stabilizer and partition tests](https://github.com/QingyunQian/OpenProblemHunter/blob/5a5fb3ad753d6f0048ee0d43c17daabb2fdb30a7/problems/quantum-information/PC-090091-weight36/proof.md) with cap 40. For clarity the search maintains a selected subset $S$ and a free set $F$. On a possible path to the chosen translate we have $S\subseteq L\subseteq S\cup F$.

* For each selected U point consider the other occupied slots on its three incident Z rows, taking the maximum slot index or zero for none in each row. Translate a lexicographic maximizer in row order $1,2,0$ to point zero. Branch on its three rows in that order, trying descending free slots and forbidding prior siblings. These rows share only the root. This fixes its three digits. If another point exceeds that score, or a pair would already exceed its first digit, that choice cannot be part of this translated minimizer.
* A single X row cannot contain four selected points or three with at least two from U. Toggling the row would improve the pair of costs. Likewise the symmetric difference of two overlapping X rows has size ten. More than five selected there is impossible. At exactly five, selecting more than half its U points is impossible too. This reasoning uses monotone lower bounds on the final overlaps.
* At a nonempty closed support, meaning zero Z syndrome, an optimal completion is possible only if it is already a logical. Otherwise the closed subset is a stabilizer and deleting it from the completion gives a lighter logical. The audit constructs a basis of four representatives for the Z kernel of the X checks modulo the Z stabilizers. Orthogonality to these four and to all Z rows is equivalent to membership in the X row span, by taking the orthogonal complement of the entire kernel. At an odd Z row any completion must use at least one free site of that row. Branching on its largest free slot used in $L$ preserves the invariant.
* After the first three splits the ordering of [#12134](https://github.com/OpenRSI-Foundation/physics-commons/issues/12134) selects the odd row minimizing $2|r\cap F|-3h(r)$, where $h(r)$ counts incidences of the free candidates with other odd Z rows. Ties use row order. This changes search order only. Every split still covers all choices for the largest used free slot. The proof reader recomputes this order from the incidence lists.

## Weighted demand with a separate priority for each private row

Pack odd Z rows greedily in the fixed order, requiring their nonempty free sets $C_r=r\cap F$ to be pairwise disjoint. An odd row with no free site is impossible. For the packing $P$ put
$$
 R=\bigcup_{r\in P}C_r,\qquad e=40-|S|-|P|.
$$
Any completion must use at least one additional point per owner $r\in P$. At most $e$ additional sites can lie outside $R$. Negative $e$ is impossible.

An even Z row $x$ with $x\cap R=\{q\}$ is private to $q$. Its owner $r(x)$ is the packed row with $q\in C_{r(x)}$. Let $D(q)$ be the private rows of $q$. If $q$ is selected, each $x\in D(q)$ must be repaired by some point of $F\setminus R$ because the row is currently even and no other point of $R$ can change it. A point belongs to three rows, one of them the packed row, so $|D(q)|\le2$.

Write $m_r=\min_{q\in C_r}|D(q)|$. As in [#12134](https://github.com/OpenRSI-Foundation/physics-commons/issues/12134) keep only active owners, those with $m_r>0$, in the charge calculation. All packed rows still contribute to $R$ and the subtraction in $e$. Fix one actual completion point per active owner, called its marked point. Only the private rows of marked points are required demands. No outside site $j$ can repair two required rows of one owner. Such rows would share both $j$ and its marked point, contradicting pair uniqueness. This also proves $m_r\le e$ and $\sum_r m_r\le3e$ as necessary conditions.

The new step is to price the two simultaneous demands of a candidate differently from a single demand when the same owner has a cheaper alternative. For each private row $x$ of an active owner, with private point $q$, set
$$
 \beta_x=
 \begin{cases}
   1 & |D(q)|=2\text{ and }m_{r(x)}=1,\\
   2 & \text{otherwise}.
 \end{cases}
$$
Write $J(j)$ for the private rows of active owners through an outside site $j$. For $x\in J(j)$ put
$$
 L(x,j)=\beta_x+
     \sum_{\substack{r\ \mathrm{active}\\ r\ne r(x)}}
            \max\big(\{0\}\cup\{\beta_y:y\in J(j),\ r(y)=r\}\big).
$$
In particular the contribution from the owner of $x$ is exactly $\beta_x$, even if another candidate of that owner would have higher priority. Give $x$ the charge
$$
 a_x=\frac{60\beta_x}{\max_{j\in x\cap(F\setminus R)} L(x,j)} .
$$
Use infinite charge for the empty maximum. All nonempty loads lie in $\{1,\ldots,6\}$, so the finite charges are integers.

Assign each required row to any one of its actual outside repairs. For a point $j$ used by the assignment, put $B_j=\sum_{x\text{ assigned to }j}\beta_x$. At most one assigned row comes from each owner. Thus for **each** assigned $x$ we have $L(x,j)\ge B_j$ and $a_x\le60\beta_x/B_j$. Summing gives at most 60 at $j$. Minimizing separately per owner can only lower the total. Consequently
$$
              \sum_{r:\ m_r>0}\min_{q\in C_r}
                      \sum_{x\in D(q)}a_x\le60e.               \tag{1}
$$
This argument allows other points of the same owner to be selected, as well as additional parity constraints on the repairs. It bounds the cost of just the specified demands.

The [separate proof reader](patch40.py) evaluates (1) directly for leaves that reach this test. It uses $60\cdot41$ for an impossible demand, larger than the whole budget. The [producer](priorities.patch) may skip this test when $e\ge10$ or $10\sum_r m_r\le13e$, permitting extra exploration. When it does use the test, every demand costs at least 12 since $L(x,j)\le\beta_x+4$. A single demand always has priority two and thus costs at least 20. This permits terminating a minimum at 20 and skipping any candidate already known to cost at least the current minimum. The producer's sentinel of at least 1,000 is above its tested budget of at most 540. Acceptance relies on the separate reader.

## Combining the certificates

Each node is one preorder bit, with one for a split and zero for a leaf. The proof reader reconstructs the state, branch order, candidates and leaf justifications. A split on a row with no remaining sites among the three seed rows has no descendants. A nontrivial logical at any closed leaf fails the exclusion. Truncation, extra bytes, nonzero padding, invalid splits and leaves without a justification are rejected.

Depth starts at one. Before reading a bit at depth nine, assign consecutive indices starting from zero. Part $i$ owns exactly those indices congruent to $i$ modulo 1,536. The upper decisions at depths one through eight are compared bit for bit over every part. Identical upper decisions and deterministic ordered child lists give identical frontier indices by induction. The traversal restores the state after each child. Each depth-nine subtree therefore occurs in exactly one part. An extra empty residue class replays only the common prefix and counts its decisions, allowing the removal of 1,535 duplicate copies of those visits.

## Replay result

All 1,536 parts passed. The [reader record](result.txt) gives the size, SHA-256 and counts of every part. The 5,207,165,454 bytes encode 41,657,318,244 visits including repeated prefixes. Each part reports the same 41,280 depth-nine positions and the same sequence of 15,998 upper decisions. This sequence contains 15,622 splits, 310 symmetry cuts, four empty-row leaves and 62 two-row improvements. Subtracting 1,535 copies of each of these counts gives the following mutually exclusive outcomes.

| Reader decision | Visits |
|---|---:|
| Split | 10,821,851,080 |
| Root symmetry | 904,356,277 |
| Odd row with no candidate | 300,379,713 |
| Packing or unweighted demand | 6,532,012,669 |
| Two-row improvement | 457,863,121 |
| Weighted demand | 22,616,298,177 |
| Zero syndrome, trivial class | 277 |
| Zero syndrome, nontrivial class | 0 |
| **Total** | **41,632,761,314** |

These numbers count visits in the reduced tree. Different leaves can represent equivalent supports.

### Independent checks of the 277 closed leaves

The producer reports 240 closed terminations. The reader classifies 37 more visits in 21 parts as closed because its leaf test checks closure before checking an improving pair of X rows. The producer can return at the pair test first. Both programs agree that these visits are leaves.

To check this explanation, [instrumentation](closures.py) recorded the support both at ordinary closure and on an early pair return with zero syndrome. It regenerated the 108 parts containing any reader closure and matched every tree digest. The [support log](closures.txt) has exactly the reader's count in each part. All 37 early cases have a strictly improving X-row pair. For every one of the 277 visits we checked zero Z syndrome and membership in the X stabilizer span by binary elimination. These additional checks are separate from the proof reader.

A [standalone check](basis.py) reads the original dense files [Hx](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/BB_1080_4_34to48_Hx.txt) and [Hz](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/BB_1080_4_34to48_Hz.txt) and the [weight-48 witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/BB_1080_4_34to48.X.w48.txt). It computes [an explicit X-row decomposition](decompositions.txt) for each closed leaf, checks the indicated sum and independently verifies the upper endpoint. This short calculation checks the listed supports. The coverage assertion depends on the full replay.

### Conclusion

There is no path to a minimizing logical of weight at most 40. The sum of all Z rows is the all-ones vector since each column has weight three, so every X logical has even weight. This excludes 41 as well. The duality and witnesses then give
$$
 42\le d_X=d_Z=d\le48,\qquad d\in\{42,44,46,48\}.
$$
The exact minimum remains open. The argument uses computer assistance and has no formal verification.

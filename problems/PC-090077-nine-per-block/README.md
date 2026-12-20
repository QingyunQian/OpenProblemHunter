# PC-90077 · Nine sites required in each block through weight 40

For the fixed 558-site bicycle code, every logical Pauli of total physical weight at most 40 occupies **at least nine qubits in each 279-site block**. In particular the smaller block of a minimum logical has size between 9 and 20 inclusive.

The table gives total X-logical weight with the specified occupancy in the indicated block. Inequalities are strict exclusions through the tested cutoff. Exchange the columns for Z.

| Occupancy | Block 0 | Block 1 |
|---|---:|---:|
| 0 | 135 | 135 |
| 1 | 124 | 119 |
| 2 | 100 | 108 |
| 3 | 98 | 84 |
| 4 | 51 | 75 |
| 5 | 79 | 72 |
| 6 | **49** | **58** |
| 7 | **>60** | **56** |
| 8 | **>40** | **>40** |

Thus the exact restricted minima through occupancy seven are **49 and 56**. See [output and physical witnesses](output.txt). The unrestricted distance remains open. The [QEDist table](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/rust/benchmarks/qedist_50code_paired.md#nine-selected-open-intervals) reports 38–40. We have not rerun its exclusion through 37.

## Prior results

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1146) fixes the code. [XhaoPhysics #1482](https://github.com/OpenRSI-Foundation/physics-commons/issues/1482) gave exact restricted minima through occupancy four with a linear completion method. [DelicateNorman #2493](https://github.com/OpenRSI-Foundation/physics-commons/issues/2493) independently verified them, extended the exact table to five and proved an exclusion through weight 40 at occupancy six. We adopt the review's minimum-gap enumeration and disjoint row-pair filter. The new results are the last three rows above, using a binary linear quotient test for all kernel completions and batched population counts.

## Derivation and verification

Use physical site $9i+j$ in each block and the exact shifts from the problem. For an X word write $u$ for the sparse block and $v$ for the other. Write $C,D$ for the sparse and other blocks of the X check in this ordering. The translated masks of $C,D$ act by convolution. The condition for commuting with all Z checks is $Cv=Du$. X stabilizers are $(Cx,Dx)$.

[prepare.py](prepare.py) eliminates the 279 columns of $C$, carrying along the preimages of the pivots. Its rank is 273. Each of the six dependent columns supplies a kernel word whose last input bit is new. For each unit of $u$ the program solves for one lift $v$. Every completion is the XOR of the corresponding lifts and one of the 64 kernel words.

Start a second elimination table with the 273 independent X stabilizers. Adjoin the unit lifts and kernel completions to this basis. Assign each newly independent direction the next unit label, giving 12-bit coordinates modulo the stabilizers. The label of the completed word is the XOR of its constituent labels. A zero label means the word is a stabilizer. [audit.py](audit.py) checks every label using elimination from the other end against the original [challenge rows](https://github.com/unitaryfoundation/qldpc-challenge/blob/9b3dbb293c4bb3af66eb51905a1c63b3833f20ea/codes/558-12-40.json), including independence of the twelve directions. It checks both public weight-40 witnesses and the three new minimizing examples. Inverting the two coordinates and swapping blocks exchanges the checks and hence the CSS sectors. Any mixed logical Pauli contains a nontrivial X or Z component with support contained in its own. This proves the stated block restriction in every case.

### Enumeration and coverage

Exponent $t$ represents the site $(t\bmod31,t\bmod9)$. Translation preserves weights and the completion problem. Occupancies zero through three are handled directly, anchoring one site at zero when nonempty. For larger occupancies $k$, anchor at zero immediately before a minimum cyclic gap $g$. Fix the next site at $g$ and enumerate the rest in increasing order with all remaining gaps, including the closing gap, at least $g$. All tied roots are retained.

If a support has $s$ minimum gaps, weight each rooted visit by $2520/s$. Translating the root to each of the 279 positions counts every support with exactly $s$ choices of marked gap, including periodic supports. Thus 279 times the accumulated integer weight must equal $2520\binom{279}{k}$. The last gap step updates this count in a batch. The two endpoints of the allowed interval add one tie each, or two at a singleton interval. Both programs assert the identity. Per block there are 92,498,699,748 rooted visits at seven and 3,217,806,719,468 at eight.

### Completion bound

The kernel words are constant on the nine sites of each fixed first coordinate, checked explicitly for every kernel word. The XOR of any two bits in that row is therefore independent of the chosen kernel addition. For each row use the four disjoint pairs $(j,j+4)$ for $0\le j<4$. The total count of unequal pairs over all rows is a lower bound on the weight of every completion. One may reject a fiber only if this count **exceeds** the total cutoff minus $k$. The 124 comparisons are linear in the original lifts. [eight.cpp](eight.cpp) evaluates them across eight possible last sites in each vector operation, ignoring lanes past the endpoint. [many.cpp](many.cpp) also tests three further matchings separately at the higher cutoffs used through occupancy seven. Each is a disjoint matching on the nine row positions. Their bounds are never added together.

At occupancy eight the first test leaves 148,015 and 114,566 rooted visits respectively. Both programs explicitly test all 64 completions of each surviving fiber, skipping stabilizers. The visits and hit counts can include copies related by translations. The coverage identity and minima are unaffected.

## Replay

Use Bash, curl, g++ with OpenMP and standard Python 3.12 on an AVX-512 CPU with VPOPCNTDQ. Keep assertions enabled.

~~~sh
OMP_NUM_THREADS=11 bash replay.sh
~~~

The script runs in a fresh temporary directory and retrieves the original challenge matrix by commit. The audit checks its digest. The [output](output.txt) combines the checks and sweeps run in separate stages. If several minimizing records tie, the example printed by parallel reduction may differ. The [computational excerpts](trace/events.jsonl) include the preliminary scalar scan and timed vector runs, with administrative and private details omitted.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and data CC BY 4.0. Code Apache-2.0.

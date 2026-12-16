# The exact distance of case 7 is 38

For the fixed [PC-90101 instance](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186) I obtain
$$
d_X=d_Z=d=38.
$$
Here the cost is physical Hamming weight and syndrome measurement is ideal. The lower bound is a finite computer-assisted proof. It starts from the defining matrices and does not require the lower bound of 34 from the [first version](https://github.com/QingyunQian/OpenProblemHunter/tree/32be675569d22466fe1d6eb590a6b8e06bceafde/problems/PC-090101-lifted-distance).

## 1. Matrices and coordinates

Use the [frozen case 7](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L247-L276) and its [translation matrices](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L158). Take $G=C_3\times S_3$ acting on the first and last three letters, respectively. List its six-image tuples lexicographically. The product $xy$ sends $i$ to $y(x(i))$. [instance.py](instance.py) lists the four local binary matrices $H_A,G_A,H_B,G_B$ and both ordered generator multisets $A,B$ in the frozen order. Keep repeated generators. The first permutation is the identity. The second, as a one-based list of images, is $(1,2,6,5,4,3)$. Write $P$ for its zero-based version. The [source check](check_source.py) compares the input parameters to the frozen Julia text.

For $0\le i<8$, $0\le j<6$, index a physical column by $q=18(6i+j)+\operatorname{index}(g)$ starting at zero. A different group listing in the constructor permutes columns and rows consistently. Define $\ell=A_i^{-1}g$, $r=gB_j$. In the following table a subscript on a matrix selects one column.

| Matrix | Left vertex | Left label | Right vertex | Right label |
|---|---|---|---|---|
| $H_X$ | $g$ | $(H_A)_i\otimes(G_B)_j$ | $\ell B_j$ | $(H_A)_i\otimes(G_B)_{P(j)}$ |
| $H_Z$ | $r$ | $(G_A)_i\otimes(H_B)_{P(j)}$ | $\ell$ | $(G_A)_i\otimes(H_B)_j$ |

Each label is a vector of 12 bits in the check rows of its vertex. The remaining rows of the column vanish. The formula follows by inverting the row-to-column maps $h\mapsto A_i h$ and $h\mapsto h B_j^{-1}$ in the source. The [audit](audit.py) constructs each row independently using the forward maps and checks equality with the column construction. Reordering the rows by vertex does not change any kernel. Both $432\times864$ matrices have rank 428 and $H_X H_Z^T=0$. This gives $k=8$.

## 2. Upper bounds, parity and logical tests

[Two explicit zero-based supports](witness.txt) both have weight 38. For X set $(H,S)=(H_Z,H_X)$, and for Z set $(H,S)=(H_X,H_Z)$. For each support indicator $w$, direct binary arithmetic gives $Hw^T=0$ and $\operatorname{rank}([S;w])=429$. Thus each sector has a logical of weight 38.

Appending the all-ones row to either check matrix leaves rank 428. Every element of either kernel has even weight. It remains to exclude every nontrivial logical through weight 36, independently in the two sectors.

For each sector, extend the rows of $H$ to a spanning set of $\ker S$ by adding eight rows $T$. The generator verifies the new rank 436 and orthogonality to $S$. Now $\ker[H;T]$ contains $\operatorname{row} S$ and has the same dimension 428. Consequently a zero-syndrome word is a logical exactly when its eight-bit tag $Tw^T$ is nonzero. This test covers the entire logical quotient.

## 3. Five free blocks and symmetry

The 18 right vertices of $H$ partition the qubits into blocks of size 48. At each right vertex the selected labels must XOR to zero. These labels are nonzero and pairwise distinct. Every occupied block therefore has degree at least three. At weight at most 36 there are at most 12 occupied blocks. A local enumeration through weight six gives 32, 108, 672 and 3,808 words of weights three, four, five and six, respectively. The audit separately counts them by a dynamic program over the 4,096 binary syndromes.

The coordinate change $g\mapsto cg$, where $c$ is the cycle $(1\,2\,3)$ in the first factor, adds six modulo 18 to the group index. Centrality implies that it shifts both endpoints by six and preserves both labels in each matrix. The audit checks the permutation on all 864 columns for both matrices. It preserves weight, kernel membership and stabilizer membership, even when it changes the tag of a logical.

Choose five highest-degree blocks as free, padding with empty ones if necessary. Among all choices over ties and the three simultaneous rotations of the word, maximize their mask $\sum_{i\in F}2^i$. Thus this mask is the largest of its three rotations. Each orbit has size three since a union of three-cycles cannot have size five. The computation uses $\binom{18}{5}/3=2856$ representatives in each sector. Moreover, each exterior block tied with a free block must have a smaller index than that free block. Otherwise an exchange would increase the mask. Denote the increasing free indices by $f_0,\ldots,f_4$.

## 4. Complete exterior schedule

Write the $s$ positive degrees in descending order as $d_1,\ldots,d_s$. Then $j d_j+3(s-j)\le36$. The table bounds the degrees outside $F$, starting at $d_6$.

| $s$ | Exterior caps | Matching rule |
|---|---|---|
| At most 5 | Empty | Search the free kernel |
| 6 | 6 | Single word |
| 7 | 5,5 | Two words on distinct blocks |
| 8 | 5,4,4 | A singleton against an unordered pair |
| 9 | 4,4,4,4 | First two indices against the last two |
| 10 | 4,3,3,3,3 | A pair against a selected triple |
| 11 | Six threes | First three indices against the last three |
| 12 | Seven threes | First three indices against the last four |

For ten occupied blocks, an exterior four forces six fours and four threes. That four must lie below $f_0$. Store it together with one three. Also store every pair of threes to allow for an all-three exterior. Color the 13 exterior positions by their ranks modulo three. Query triples of threes that are monochromatic or have a doubled color $a$ and one occurrence of $a+1\bmod 3$. Every four-set contains such a triple. With no three equal, the counts are $2,2,0$ or $2,1,1$ up to permutation, and a doubled color has an occupied successor. In the all-three case apply this to any four of the five. Overlapping pairs and triples are discarded.

For eleven occupied blocks at most three degrees exceed three. At least two free blocks therefore tie the exterior threes. The least such free index is at most $f_3$, so all exterior indices are below $f_3$. Exactly $f_3-3$ available positions lie there. For twelve occupied blocks all degrees equal three and all exterior indices are below $f_0$. For both sizes, within the eligible prefix, store triples allowing room for the last three or four positions. Query those suffixes starting after the first three available positions and require the last stored index to precede the first queried index. Every ordered split occurs.

The audit enumerates the integer degree partitions, all 715 four-sets for the color condition, the ordered splits and 5,250,960 eleven-site tie cases. With fewer than three exceptions one can mark additional highest-index threes among the free blocks to bring the number of marked sites to three. The two largest unmarked occupied indices are still free.

## 5. Elimination, matching and branch bounds

[The search](tag.cpp) first eliminates the 12 right equations on each free block. Each new dependent column gives a local kernel vector with that column and earlier columns only. These vectors form a basis by independence and rank-nullity. Eliminate the images of these vectors in the 216 left rows, carrying their actual 240 physical bits and their tags. This gives a basis for the joint free kernel $K_F$ and a linear reduction of the left syndrome modulo the free image.

The projected syndrome of any combination of exterior words is the XOR of the projected syndromes of its bits. The combination admits a completion exactly when the result vanishes. The carried masks then give one completion $v$, and the complete set of free assignments is $v+K_F$. The carried tag includes the exterior bits. A zero tag permits skipping the family only if all kernel directions have zero tag. There is one free-set representative with a nonzero kernel tag in each sector, index 1254 for X and 1952 for Z. These cases retain equal-tag matches. The audit repeats the dimension and tag tests using the low pivot first on all 432 original rows.

For a meet-in-the-middle split, exact zero residual requires identical projected syndromes on the two halves. A linear 32-bit fingerprint of the projected syndrome filters pairs. Its low byte selects one of 256 buckets. For stages three through seven, the next 24 bits index groups and the eight tag bits distinguish groups within a key. Every stored entry remains linked. Equal tags are discarded only under the preceding kernel test. The program checks the complete 216-bit residual before accepting any family. Thus a fingerprint collision can increase work but cannot remove an admissible combination. A general local index is below $13\cdot812<2^{16}$, and a degree-three index is below $13\cdot32<2^9$. In the four-word suffix the first two block indices are fixed by the loops, so five bits each suffice for their local choices.

For each surviving family, let $a$ be the maximum exterior degree, zero for the empty exterior. Subtract the exterior weight from 36 to obtain the free budget. Every chosen free block weighs at least $a$. A bit absent from the supports of all remaining kernel directions is already fixed. Summing over free blocks the larger of $a$ and the number of fixed ones gives a lower bound. Visit both coefficient choices unless this bound exceeds the budget. The basis changes add one direction to another or permute directions and hence preserve the whole affine space. At each leaf use the physical weight and tag. A nonzero tag at weight at most 36 aborts the run with its support.

## 6. Exhaustion and checks

| Sector | Free masks | Exact matches with possible nonzero tag | Families within the initial budget | Recursion nodes passing the bound | Logical hits through 36 |
|---|---:|---:|---:|---:|---:|
| [X](X36.txt) | 2,856 | 5,629,366,190 | 5,409,263,184 | 307,094,093 | 0 |
| [Z](Z36.txt) | 2,856 | 4,869,840,374 | 4,685,921,350 | 290,052,350 | 0 |

Counts include repeated coverage. The primary transcripts reproduced byte for byte after swapping machines. [A second elimination](alternate.py) processes 432-row physical columns directly, in reverse order within each block and with low pivots first. It changes the fingerprint seed and removes the degree floor from the recursive bound. It agrees on the masks, nullities, kernel tag flags and both family counts in every stage. It shares the schedule and match implementation with the main program. [Positive controls](trace/control.txt) raise the cutoff to 38 on one selected system per sector. Each produces a weight-38 support verified directly against the matrices. The controls make no exhaustion claim at 38.

The completeness argument and the two exhaustive runs exclude every logical through weight 36. Parity excludes 37. Section 2 attains 38 in both sectors, proving the claim.

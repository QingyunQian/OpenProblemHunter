# H41. Exact reduction of the low-weight quantum spectrum to one classical code

Let $C$ be the binary $[328,205]$ code defined by the cyclic check $A$ below, and let $C_w$ count its words of weight $w$. For the [fixed PC-90073 matrix](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H41-3X8.json) the following conclusions hold separately in each CSS sector.

* **Distance.** $d_X=d_Z=d(C)$. Finding the exact integer is still open.
* **Low weights.** For $1\le w\le24$, exactly $8C_w$ nonidentity logical classes have minimum representative weight $w$. Each has a unique representative through weight 24. Every one of these representatives is a single light row.
* **Multiplicity and rank.** We exhibit 615 classical words of weight 24 and hence 4,920 distinct weight-24 classes per sector. There may be others. Their span has dimension 1,020 and contains every logical class with even minimum weight at most 24. In particular this is the exact dimension of the span of all such even classes.

The proof is finite and computer-assisted. The check for this reduction requires only $13\le d(C)\le24$, established here independently. It does not repeat the longer earlier exclusion through weight 19. See [reproduction](README.md).

## 1. Input and conventions

Use $R=\mathbb F_2[x]/(x^{41}-1)$ with involution $a^*(x)=a(x^{-1})$. Let $A$ be the $3\times8$ polynomial matrix in [instance.py](instance.py), with each tuple listing the exponents of nonzero coefficients of an entry. It expands to a $123\times328$ binary matrix by cyclic multiplication. Put $C=\ker A$. The first three polynomial columns form an invertible $123\times123$ binary matrix. Also $A(1)=(I_3\mid 0)$.

All indices are zero-based. A physical X word is a pair of arrays $U\in R^{8\times8},Y\in R^{3\times3}$. Coefficient $t$ of $U_{ji}$ has index $41(8j+i)+t$ and coefficient $t$ of $Y_{rk}$ has index $2624+41(3r+k)+t$. These arrays are the light and heavy parts. The $H_Z$ equations at $(j,k)$ are
$$
\sum_i A_{ki}U_{ji}=\sum_r A_{rj}^*Y_{rk}=S_{jk}.
$$
Coefficient $t$ corresponds to row $41(3j+k)+t$. Transposing both arrays and keeping the same $t$ exchanges $H_X$ with $H_Z$ up to row order. [instance.py](instance.py) checks complete sparse arrays and the exchange permutation by pinned hashes. The matrices have ranks 984, are mutually orthogonal, and encode 1,025 qubits.

The light part of any X stabilizer has form $A^\dagger W$, with $A^\dagger=(A^*)^T$ and $W$ a $3\times8$ array. This follows by transposing the arrays in the $H_Z$ formula and taking the adjoint for the binary coefficient pairing. The row formulas are checked directly on the sparse matrices. Thus the light projection of each stabilizer column belongs to $\operatorname{im} A^\dagger$.

## 2. Elementary bounds on the classical minimum

An explicit classical word of weight 24 is given in [instance.py](instance.py). For the lower bound 13, [classical.cpp](classical.cpp) uses cyclic meet in the middle with two unrestricted coordinates. We give the details because only this smaller classical exclusion is needed here.

For a word of weight at most 12, the first three polynomial weights are even by $A(1)$. Choose its two largest polynomial weights as free coordinates $f,g$, preferring smaller indices on ties. Each exterior weight is at most four. Increase the largest weight by an even amount until the total is 11 or 12. This preserves the chosen pair and the exterior weights. Only the schedule is padded. The free variables are solved without weight prescriptions. [plan.py](plan.py) and [mk.py](mk.py) split every scheduled exterior pattern into disjoint halves of at most seven occupied bits each. [audit.py](audit.py) verifies this cover independently on 29,898 admissible patterns by weak compositions.

Write $a_i$ for column $i$ of $A$. With $f,g$ fixed assign each exterior half $v$ a polynomial
$$
D(v)=\sum_{i\ne f,g}\det(a_f,a_g,a_i)v_i.
$$
If two halves can be completed to a word, their determinants agree by multilinearity. Each nonempty half is enumerated up to rotation of all its polynomials. For the first polynomial of smallest positive prescribed weight choose a least numerical binary representative. All its orbits have length 41 because 41 is prime. Other coordinates in the half are unrestricted at their scheduled weights. Empty halves are retained once. Every relative shift of the two halves with agreeing full determinants is tested.

To index determinants by rotation, reduce modulo
$$
m=x^{20}+x^{19}+x^{17}+x^{16}+x^{14}+x^{11}+x^{10}+x^9+x^6+x^4+x^3+x+1.
$$
The program checks $m\mid x^{41}+1$ and partitions all nonzero 20-bit residues into disjoint cycles of length 41 under multiplication by $x$. The inverse shift to the chosen residue representative orients the full determinant. At residue zero the least of all rotations is used. Thus rotations get the same key. All hash collisions are retained. A short fingerprint may reject a bucket only when it contains a single item with a different fingerprint. Every surviving key is followed by full polynomial comparison at all shifts, binary elimination on the 82 free bits, and all nullspace combinations by Gray code. [classical.log](classical.log) records 5,721,575 queries, 2,424,084 insertions and 3,004 final assignments with no nonzero word through weight 12.

## 3. Complete heavy analysis through weight 24

Write $y=|Y|$. For each $j$, form the triple $S_j=(S_{j0},S_{j1},S_{j2})$. The least weight of an $A$-preimage of $S_j$ is bounded below by $p(S_j)$, the minimum cost found among all words of weights 0, 1 and 2, or 3 if absent. For a proposed nonzero heavy part we may discard it if
$$
y+\sum_{j=0}^7p(S_j)>24.
$$
All others are printed as exception records and resolved in Section 4. Every rotation below acts on all polynomials simultaneously.

### Small heavy supports and low-cost triples

[small.cpp](small.cpp) first enumerates $1\le y\le4$. Rotate a chosen bit in the earliest occupied heavy polynomial to exponent zero and enumerate all subsequent positions in increasing order. This gives 23,023,755 visits including repeats.

Let $a\le b\le c$ be the three least weights of light rows. If their pattern is one of
$$
000,\ 001,\ 002,\ 011,\ 012,\ 111,
$$
enumerate every triple of row locations and assignment of that pattern. Rotate one occupied bit of a selected light row to exponent zero for nonempty patterns. Every polynomial index is tried, and all other bit positions are free subject to distinctness.

Once three light rows have been specified, for each $k$ the three heavy polynomials $Y_{\cdot k}$ must map to three known $S_{jk}$ under the same $123\times123$ binary map. All 56 such maps have rank at least 120, independently checked on the original sparse rows. Elimination enumerates all affine completions of each component through weight 24 and forms every triple of total weight at most 24. There were 193,231,416 light placements. None had a nonempty heavy completion through the cutoff.

### Sparse single-row search for the remaining cases

Now $y\ge5$ and $a+b+6c\le24-y\le19$. If $c\ge3$, necessarily $c=3$, $a+b\le1$, $a=0$ and $y\in\{5,6\}$. If $c\le2$ and the triple was not covered above, then $c=2$, $a+b\ge2$ and $y\le10$. Hence it suffices to try these choices of one light row.

1. A zero row for $y=5,6$. This includes the $003$ and $013$ patterns.
2. A singleton row for $5\le y\le10$ whenever a singleton is present.
3. A weight-two row for $5\le y\le10$ if no singleton is present. When $y\ge9$, at most 15 light bits are available, so at least one of the eight light rows must be empty. In this branch require a common empty target row in all three components. Since every map column is nonzero, no component then has weight one.

[mid.cpp](mid.cpp) tries each of the eight row locations. A singleton is rotated to exponent zero. A pair in distinct polynomials is rotated to place the earlier polynomial's bit at exponent zero. For a pair in one polynomial use offsets 1 through 20 after choosing the first endpoint. The two choices of endpoint give opposite offsets modulo 41.

At a chosen row $j$ the three maps from $Y_{\cdot k}$ to $S_{jk}$ each have 41 output bits and 123 input bits, with columns $x^t A_{rj}^*$. Every column has one or two bits. Try all component weight triples in the stated ranges. An independent table of zero, one and two columns provides a necessary minimum weight for each of the three component targets. No nonzero single column maps to zero. For a singleton all three targets are nonzero. For a pair at most one component vanishes, checked on every light pair. This bounds each component by eight in the enumerated profiles. Indeed three nonzero targets leave at least two bits outside any component. In the pair case with a zero component, total weights through eight give the cap directly, and above eight every nonempty component costs at least two.

The function **listall** lists every subset of allowed columns matching a target within the weight cap. At a nonzero residual choose its first set bit. A valid extension must contain at least one remaining column touching this bit. Branch on the first such selected column and forbid earlier touching columns. This partitions extensions without requiring subsequent choices to cover the same bit. Prune if half the residual weight rounded up exceeds the remaining capacity. At zero residual emit the current support, then continue if at least two bits remain by choosing the least additional column and forbidding all earlier ones. This last step retains disconnected zero-sum components. Combining all lists at the prescribed weights and applying only the common-zero-row test above gives 34,110,273 candidate visits.

## 4. Classification of exceptions

[checkmixed.py](checkmixed.py) recomputes the heavy syndromes directly from the sparse source formulas. Among the small supports 57 visits reached the provisional cutoff. For every such support, including all 51 at cost 24 and six at cost 23, refining $p$ by testing each possible single column against the table of pairs lifts the bound above 24. This refinement assigns four to a syndrome absent through weight three.

The sparse-row search has 192 surviving visits, counting repetitions. Each heavy support is exactly the heavy part of an $H_X$ row whose individual light row weights realize all eight bounds $p(S_j)$, each at most two. These are 72 visits at weight 20 and 120 at weight 21. If another light completion had total weight at most 24, then its excess over the displayed row would be at most four, with nonnegative excess in each light row. Its difference from that row would belong to $C$ separately at each position and have weight at most $2+4+2=8$ there. Section 2 rules out any such nonzero difference.

Consequently every word with nonempty heavy part through weight 24 is an individual stabilizer row. Rotation preserves the row set. Conversely all 984 $H_X$ rows are distinct and have nonempty heavy part. Of them 369 have weight 20 and 615 have weight 21.

## 5. Logical spectrum

When $Y=0$, each light row is in $C$. As $d(C)\ge13$, a nonzero word of weight at most 24 with zero heavy part occupies exactly one light row. We show that all such words are nontrivial and pairwise inequivalent, including across different weights.

Let $J=1+x+\cdots+x^{40}$. On deleting any one or two output polynomial coordinates from $A^\dagger$, the remaining binary map has nullity exactly the number of deleted indices in $\{0,1,2\}$. This is checked in [audit.py](audit.py). The independent null vectors are $Je_r$ for precisely those deleted indices, because $Jp=Jp(1)$ and $A(1)=(I_3\mid0)$. Thus a stabilizer supported in at most two light rows has every light entry either zero or $J$. This excludes a single nonzero row of weight at most 24 and the difference of two such words occupying different rows.

Two distinct words in the same light row could differ in at most one $J$ block, since two such blocks would have weight 82. If they differ in one $J$ block, the common exterior support has size at most $\lfloor(48-41)/2\rfloor=3$. No such nonzero classical words exist. To check this, for every possible free block project the 287 exterior bit columns of $A$ modulo the span of the 41 free columns. The projected columns are distinct, nonzero and no pair sums to another. Therefore no one, two or three exterior bits can be completed. On the free block alone the only possible nonzero kernel word is $J$, by the one-block rank test. Its weight is 41.

This proves the low-weight counting formula and uniqueness. A single-row lift of a minimum classical word is available because $d(C)\le24$. No lighter logical word can exist by the classification. This proves $d_X=d(C)$, and sector exchange proves the Z result.

## 6. Explicit class count and exact even-class span

Two randomized information-set runs produced 66 weight-24 hits from 15 cyclic orbits. [classes.py](classes.py) validates the supports directly. Rotations give 615 classical words spanning dimension 204. Placing them in each light row gives 4,920 distinct logical classes of minimum weight 24 in each sector, also checked by direct normal forms modulo the corresponding stabilizer space. Their quotient rank is 1,020.

For X classes define five binary linear functionals
$$
\pi_j(U,Y)=\sum_{i=3}^7 U_{ji}(1),\qquad 3\le j\le7 .
$$
They vanish on stabilizers since $A(1)=(I_3\mid0)$. They map onto five bits, witnessed by a single $J$ in each respective light row at column 3. These test vectors are valid kernel words. Every even-weight logical representative through weight 24 occupies one light row, and its first three polynomial weights are even. Its five functionals therefore vanish. Their common kernel in the 1,025-dimensional logical quotient has dimension 1,020, attained by the explicit classes. The Z functionals are obtained by transposition. This rank statement neither claims completeness of the weight-24 list nor fixes the exact distance.

# Exact distance of the H33 cyclic lifted product

**Claim.** For [PC-90072](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90072), both CSS distances are 18. The computational lower bound below excludes every nonzero kernel word of weight at most 17, including any stabilizer of that weight. It is independent of earlier published lower bounds.

## 1. Coordinates and reduction

Use the pinned [QEDist data](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H33-3X9.json). All indices are zero based. Work in $R=\mathbb F_2[x]/(x^{33}-1)$, with coefficient weight and involution $f^*(x)=f(x^{-1})$. Let $A$ be the $3\times9$ matrix of polynomial entries given by the exponent lists in [instance.py](instance.py). A vector consists of two arrays of polynomials,

$$
 U_{ji}\quad(0\le j,i<9),\qquad Y_{rk}\quad(0\le r,k<3).
$$

The coefficient of $x^t$ is qubit $33(9j+i)+t$ or $2673+33(3r+k)+t$, respectively. For $H_Z$ the syndrome at $(j,k)$ is

$$
  \sum_i A_{ki}U_{ji}+\sum_r A_{rj}^*Y_{rk}.
$$

The coefficient at $t$ is row $33(3j+k)+t$. The permutation transposing both arrays, with $t$ unchanged, takes $H_Z$ to $H_X$ up to row permutation. The two matrices have rank 891 each, orthogonal row spaces and encode 1188 qubits. All sparse arrays and the exchange permutation were compared exactly to the fixed file. [instance.txt](instance.txt) records the array hashes, using compact JSON without whitespace.

The published X witness has support

    12 16 66 89 118 130 147 162 170 177 188 197 211 239 242 249 264 284

The script checks its zero $H_Z$ syndrome and the increase in rank from 891 to 892 on adjoining the vector to $H_X$. The transposed support gives the Z witness and is checked separately. Thus it suffices to exclude every nonzero vector of weight at most 17 annihilated by $H_Z$.

## 2. Light columns only

When $Y=0$, the nine light blocks $U_{j,\cdot}$ obey separate copies of $Au=0$. One nonzero block would have weight between 1 and 17. This gives a classical problem on 297 bits with 99 equations.

### Schedule

Write $w_i$ for the nine polynomial weights of $u$. Evaluation at $x=1$ gives $A(1)=(I_3\mid0)$, so $w_0,w_1,w_2$ are even. Designate the two highest weights as free indices $f,g$, resolving ties by smaller index. All remaining weights are at most 5. To list the exterior weight vectors it suffices to process total weight 16 and 17. Indeed a smaller vector can be padded by increasing the largest weight by a multiple of two until one of these totals is reached. This preserves the free pair and every exterior weight. Free polynomial coordinates are always solved with unrestricted values, so the padding is solely a device to generate the schedule.

[plan.py](plan.py) and [makeplan.py](makeplan.py) enumerate these vectors. Each is split into two disjoint sets of polynomial coordinates with their prescribed weights. The cost heuristic affects speed only. It checks that the sums of the split patterns give precisely the requested exterior vectors. The two halves each have weight at most seven. Multiple table patterns sharing a query pattern are handled together.

### Cyclic meet in the middle

Let $a_i$ be column $i$ of $A$. For an exterior half $v$, form

$$
 D(v)=\sum_{i\ne f,g}\det(a_f,a_g,a_i)v_i \in R .
$$

This is a necessary filter. For any solution with halves $v,w$, $D(v)=D(w)$, by multilinearity over the commutative ring $R$ and characteristic two. No inverse of the minor matrix is required. The filter can have a kernel, and all surviving candidates undergo exact binary elimination.

Both halves can be indexed independently modulo cyclic shifts. In each nonempty pattern take its lowest positive weight polynomial, breaking ties by the smaller index, and retain only placements in which that polynomial is the least unsigned 33-bit integer in its rotation orbit. Its constant bit is necessarily one, since otherwise a right shift decreases it. All other polynomials of that half are unrestricted at the prescribed weights. The empty half is included once. This list contains at least one representative of every orbit, including periodic placements. After rotating the whole solution to one table representative $v$, its query half is a rotation $x^tw$ of a query representative. Hence $D(v)=x^tD(w)$ for some $0\le t<33$.

[classical.cpp](classical.cpp) uses a rotation-invariant key. It folds a 33-bit value into 11 bits by XOR of the three length-11 segments. If the result is constant it takes the largest of all 33 rotations of the original. Otherwise the largest folded rotation has a unique offset modulo 11 since 11 is prime. It takes the largest of the three rotations of the original with that offset. Rotation-equivalent values therefore always land in the same bucket. Collisions cannot remove entries because the chains retain every insertion, all equal keys are visited, and all 33 offsets are tested exactly.

For each matching offset solve the 99 binary equations for the 66 free bits with right-hand side $A(v+x^tw)$. Gaussian elimination tracks each column dependency by its original free-bit mask. Each nonpivot dependency has its own new column and earlier columns only, so the dependencies form a basis of the kernel. A nonzero residual excludes completion. Otherwise there is a particular completion and the algorithm visits its whole affine family by the binary reflected Gray code. As supports are disjoint, the sum of the two exterior weights and the free-mask popcount is the physical weight. The program aborts upon finding any nonzero completion of weight at most 17.

## 3. At least one heavy column

Write $y_k=(Y_{0k},Y_{1k},Y_{2k})$ as a 99-bit vector and $S_{jk}=\sum_r A_{rj}^*Y_{rk}$. For each light block $j$ its 99-bit target is $(S_{j0},S_{j1},S_{j2})$. Make a table of the syndromes of zero, one or two light bits under $A$, storing the least cost for each. Charge three for an absent syndrome. These costs lower-bound the light weights, even if the syndrome is impossible. For any proposed $Y$ the sum of these nine lower bounds and $|Y|$ can rule it out. [heavy.cpp](heavy.cpp) first applies the test to all 44,253 heavy supports of weights one and two.

For $3\le |Y|\le17$, at most 14 light bits are present. Among the nine light blocks we can select three whose weights, up to permutation, are

$$
 000,\quad001,\quad002,\quad011,\quad012,\quad111.
$$

Moreover the triple of block indices may avoid both $\{2,4,5\}$ and $\{4,5,6\}$. To see this let $s$ be the number of blocks of weight at most one and $o$ the number of singletons. If $s\ge4$, choose any of at least four triples, excepting the two forbidden ones. Otherwise $2(9-s)+o\le14$ forces $2\le s\le3$ and at least one empty block. At most $2s-4-o$ blocks have weight at least three. Consequently at least $13-3s+o\ge4$ blocks have weight two. Take an empty block, another with weight at most one, and one of those at least four blocks of weight two.

For a chosen triple $a,b,c$, each of the three independent maps

$$
 y_k \longmapsto (S_{ak},S_{bk},S_{ck})
$$

has the same $99\times99$ binary matrix. Gaussian elimination checks that only the two forbidden triples have rank below 94. The other 82 maps have nullity at most five. For each allowed triple the search visits all choices of the three light words in the six patterns above, up to a common rotation. In each nonempty pattern one chosen occupied light coordinate can have exponent zero because shifts preserve all equations. In pattern 012 the singleton is the anchor, in 002 one bit of the pair, and in 111 the singleton of the first block. All nine possible polynomial indices of the anchor are tried. All other bit positions are generated without restriction except distinctness within each pair.

Linearity lets us precompute the elimination of every single light bit against the three maps, carrying the residual and the particular solution on the pivot columns. A nonzero residual in any component makes completion impossible. When the residual is zero, the code visits every sum of the particular solution with a vector from the corresponding kernel, independently for each $k$. It can discard a component of weight above 17. For every remaining combination with $1\le |Y|\le17$ it applies the nine-block lower bound, aborting if this bound is at most 17. This test remains valid if one allows a cheaper representation of the three selected blocks when computing the lower bound.


## 4. Outcomes and controls

The independently generated weak compositions in [audit.py](audit.py) cover all 677,677 polynomial weight patterns of total at most 17 with the three required parities, including the zero pattern. Their exterior patterns are covered by the schedule's 103,256 masks. The same script checks all 84 triple ranks against the original row formula.

| Test | Exact count |
|---|---:|
| Classical schedule batches | 7,393 |
| Table insertions | 1,827,940,001 |
| Query placements | 4,487,023,608 |
| Full determinant matches, counting offsets | 78,178,781 |
| Solvable residual systems | 76,944,768 |
| Free-mask completions | 132,482,176 |
| Triple placements in the heavy search | 261,050,608 |
| Heavy candidates tested, including direct small supports | 44,289 |

Counts include repeats. Both exhaustive searches completed without an offending support. As a positive control, [positive.sh](positive.sh) reruns one selected classical batch with a cutoff of 18. It finds exactly the published X support rotated by 20 positions in each polynomial. The lower bound follows from the exhaustive runs at cutoff 17.

By Sections 2 and 3 the entire kernel of $H_Z$ contains no nonzero word of weight at most 17. Transposition gives the same conclusion for $H_X$. In particular the exclusion covers the full logical quotients. Combining with Section 1 gives $d_X=d_Z=d=18$.

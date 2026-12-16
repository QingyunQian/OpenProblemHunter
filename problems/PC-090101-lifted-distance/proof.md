# Distance bounds for the 864-qubit lifted Tanner code, case 7

The fixed [case 7](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L247-L276) has
$$
34\le d=\min(d_X,d_Z)\le38,\qquad 2\mid d_X,\quad 2\mid d_Z.
$$
This leaves three possible values. The proof of the lower bound uses exhaustive binary calculations, with the exact thresholds and covers given below.

## The matrices

Use the 18 elements of $C_3\times S_3$ as six images in lexicographic order starting from zero. The first three images run over the identity and the two 3-cycles. The last three images run over all permutations of $4,5,6$. Write $xy$ for applying $x$ followed by $y$. Use
$$
q=18(6i+j)+\operatorname{index}(g)
$$
with zero-based $i,j$ indexing the two ordered multisets $A,B$. Repeated generators label distinct positions. Converting from any other group order is a uniform relabeling of both the physical columns and the group coordinates of the row blocks. Let $P=(0,1,5,4,3,2)$ be the zero-based list of images in the second local permutation. The first permutation is the identity. The frozen generators, $H_A,G_A,H_B,G_B$ and their audit are in [instance.py](instance.py) and [check_source.py](check_source.py).

The [translation matrices in the constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L158) have their ones at columns $A_i h$ and $h B_j^{-1}$ in row $h$. Inverting these rules, put $\ell=A_i^{-1}g$ and $r=gB_j$. Each qubit contributes 12-bit patterns at a left and a right vertex of each sector. If $C_i$ denotes column $i$ of a matrix $C$, the patterns in each case are

| Check | Left vertex | Left pattern | Right vertex | Right pattern |
|---|---|---|---|---|
| $H_X$ | $g$ | $(H_A)_i\otimes(G_B)_j$ | $\ell B_j$ | $(H_A)_i\otimes(G_B)_{P(j)}$ |
| $H_Z$ | $r$ | $(G_A)_i\otimes(H_B)_{P(j)}$ | $\ell$ | $(G_A)_i\otimes(H_B)_j$ |

The bit at index $3a+b$ is the product of entries $a,b$. The program compares the full matrices from this column formula with the direct forward row construction in [coverage.py](coverage.py). Each matrix has 432 rows and rank 428. The CSS orthogonality test is exact, so $k=864-428-428=8$. Both row spaces contain the all-ones vector by binary elimination. This makes every zero-syndrome word in either sector even.

## Weight 38

Let $v$ have the support in [witness.txt](witness.txt). The 38 distinct indices give $H_Xv^T=0$ and $\operatorname{rank}([H_Z;v])=429$. Thus $d_Z\le38$.

There is also a short test without rank computations. Let $w$ have the [54 listed positions](separator.txt). Checking the same two incidence formulas gives $H_Zw^T=0$. The two supports have just one common position, $q=468$. Hence $v w^T=1$, whereas every vector in the row space of $H_Z$ pairs to zero with $w$. This independently certifies the required nontriviality. The purpose of $w$ is separation, with no claim that it minimizes X weight.

## Searching through weight 32

Use $(H,S)=(H_Z,H_X)$ for X and $(H_X,H_Z)$ for Z. Binary elimination extends the rows of $H$ to a spanning set of $\ker S$ by adding eight tests $T$. The program checks the resulting rank 436 and orthogonality to $S$. For $Hw^T=0$, the tag $Tw^T$ is zero exactly when $w\in(\ker S)^\perp=\operatorname{row} S$.

Partition the qubits by their right vertices, called sources. Every source has 48 distinct nonzero local labels. Its selected labels must XOR to zero. Each occupied source therefore costs at least three units of physical weight. There are at most ten occupied sources at weight at most 32. The left vertices are unrestricted.

Adding six to the group index modulo 18 simultaneously in the qubits and the left and right vertices preserves both check matrices. It is multiplication by a central order-three element. The program also checks every column under this relabeling. In particular it preserves vanishing syndrome, membership in the stabilizer row space and physical weight, even if individual tag values change.

Choose four free sources $F$. A four-set cannot be fixed by an order-three permutation acting in disjoint three-cycles. It suffices to use the least integer mask in each orbit, hence $\binom{18}{4}/3=1020$ systems. All covers below are compatible with this reduction.

For each $F$ the search eliminates the four local systems and then the 216 left equations, carrying physical masks of the free positions and logical tags through the elimination. At both stages each dependent column yields a kernel generator containing that column and earlier columns only. The resulting independent generators span by rank-nullity. The resulting free kernel $K_F$ always has zero tag, checked again by independent lowest-pivot elimination on the full columns in `coverage.py`. This already excludes every logical supported on at most four sources by padding to size four.

Reduce each additional local word modulo the free target image. A collection of such words admits a completion exactly when the XOR of the residual syndromes is zero. Then the XOR of the free masks gives one completion. The other completions are obtained by adding $K_F$, without changing the tag. A zero tag can be discarded, and for each nonzero tag the program enumerates all $2^{\dim K_F}$ translates using binary reflected Gray code. The physical weight is the sum of the four mask populations plus the costs of the disjoint exterior words. Free positions can be empty, which causes harmless extra visits.

## Coverage by source count

For $s=5,\ldots,9$ choose four largest degrees free and write all degrees in descending order $d_1,\ldots,d_s$. Since $j d_j+3(s-j)\le32$, the following covers suffice. Equal-degree choices can be translated along with the support.

| $s$ | Exterior degree caps | Enumeration in [verify.cpp](verify.cpp) |
|---|---|---|
| 5 | 6 | Test each single word directly |
| 6 | 5, 5 | Match two singles through weight five on distinct sources |
| 7 | 5, 4, 4 | Test each pair through weight four per source against the singleton table through weight five |
| 8 | 4, 4, 4, 4 | Match increasing pairs against later increasing pairs, using the first and last pair of each four-set |
| 9 | 4, 3, 3, 3, 3 | Match a pair of degrees 3 and at most 4 against three disjoint degree-three words |

For size nine the 14 exterior labels are assigned classes $0,1,2$ by position modulo three. The triple table of queries only needs triples all in one class, or with two labels in a class $x$ and one label in class $x+1$ modulo three. Indeed take any four exterior degree-three vertices. With three in one class the first rule applies. A split of two, one and one permits the second rule with the repeated class. If there are two pairs, one class is the successor of the other. Thus one of the 144 queried triples covers three degree-three vertices and the two remaining exterior words belong to the pair table.

For $s=10$, at most two sources have degree above three. Rank each label $u$ by $u\bmod 6$, invariant under translation by six. Choose two occupied sources of smallest ranks and all exceptions as free, filling any remaining free slots from the occupied sources. The six exterior labels have degree three and rank at least the second-smallest free rank, including ties. This condition survives translation to the chosen representative. Sort eligible labels by rank, breaking ties by index. Insert triples in increasing order of last position and query all strictly later triples. The split into the first three and last three labels covers every six-set.

Local words are generated by increasing positions through weight six, continuing after a zero sum. Independent syndrome dynamic programming checks that the counts at weights three to six are 32, 108, 672 and 3,808. The cover audit also checks degree profiles, the size-eight pair split, the size-nine triples and the size-ten rank cutoff and triple split. Each packed pair index uses two 16-bit fields, each bounded by $14\cdot812-1$. Each packed triple index uses three 10-bit fields, each bounded by $14\cdot32-1$. A linear 64-bit fingerprint and an associated bit filter only screen for candidate matches. Every inserted fingerprint sets its own bit and goes into a chained bucket. The query traverses every matching entry and checks the complete syndrome and tag before accepting any family. Thus a collision cannot hide a valid match.

[The recorded search](check_output.txt) has zero hits through 32 in each sector. Evenness gives $d_X,d_Z\ge34$. The cases of weight 34 and 36 remain undecided by this certificate.

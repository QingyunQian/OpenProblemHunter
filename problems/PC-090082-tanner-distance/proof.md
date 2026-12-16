# A finite proof of the distance of TN_648_10_23to32

For the frozen matrices in [PC-90082](https://github.com/OpenRSI-Foundation/physics-commons/issues/1155), under ideal syndrome measurement and with physical qubit weight,

$$
d_X=d_Z=d=32.
$$

The upper bounds follow from two explicit vectors. The lower bound is computer-assisted. It uses neither a previous lower bound nor a symmetry assumption. [Reproduction instructions](README.md) and the two complete per-system transcripts [X](X.txt) and [Z](Z.txt) accompany the proof.

## 1. Input and upper bounds

Use zero-based qubit index $q=18(6i+j)+g$ for $0\le i,j<6$ and $0\le g<18$. The numerical permutations $A_i,B_j$ and six-entry lists $u,v$ for each matrix and side are given in [instance.py](instance.py). The endpoints for $H_X$ are $(g,A_i(B_j(g)))$. Those for $H_Z$ are $(B_j(g),A_i(g))$. For side $c=0,1$ and endpoint $p$, bit $k$ of the nine-bit label

$$
\sum_{r=0}^2 (u_i)_r\, 2^{3r}v_j
$$

is the entry of row $162c+18k+p$. Other entries are zero. The SHA-256 checks cover the 324 rows of 648 binary digits, separated within each row by single spaces and terminated by LF. They match the [frozen source files](README.md#sources).

```text
Hx  72a1ddc4a1f43f2d8291dec14659d17e73427bf662bfcc1cf21e41d4dc30ddcf
Hz  378eba74b33560fbddd23c883ba0635ad0977a1a8bc033a9160ac510082ec417
```

Direct elimination gives ranks 319 and 319 and $H_X H_Z^T=0$. The code encodes $648-2\cdot319=10$ qubits.

The X support is the published DistQLDPC GH-146 witness.

```text
1 15 37 68 87 111 136 137 143 165 171 183 209 228 229 242
282 283 300 301 313 314 325 339 361 379 411 487 500 564 606 607
```

The Z support below was recovered in this calculation. [recover_z.py](recover_z.py) independently reconstructs it by matching two outside words for free mask 65698.

```text
38 46 47 94 149 184 190 191 200 203 212 236 254 263 274 310
334 344 347 371 382 407 428 452 478 490 551 572 581 590 622 635
```

For each vector, the opposite matrix gives zero syndrome and adjoining the vector to the same-type stabilizer matrix raises its rank to 320. The supports have 32 distinct positions each. This proves both upper bounds.

## 2. Recognizing a nontrivial word

For X take $(H,S)=(H_Z,H_X)$, with the left endpoint as source. For Z take $(H,S)=(H_X,H_Z)$, with the right endpoint as source. Interchanging the two ends of every edge merely reorders syndrome equations. Both sectors are searched separately.

Extend the rows of $H$ by ten rows $T$ orthogonal to $S$, until the combined rank is 329. The code checks rank and orthogonality. Because $648-319=329$, the augmented row space is $\ker S$. A word $w$ with $Hw^T=0$ is in $\operatorname{row}(S)$ exactly when its ten-bit tag $Tw^T$ vanishes. We test all ten bits at once.

The 18 source vertices partition the 648 qubits into groups of 36. A local choice of edges must XOR to zero on its nine source equations. All labels within one group are nonzero and pairwise distinct, so any nonempty local word has degree at least three. The physical weight is the sum of the source degrees. A candidate of weight at most 31 occupies at most ten sources. We impose no restriction on the other side.

## 3. Four unrestricted sources

For each four-subset $F$ of the 18 sources, solve on all 144 qubits in these blocks. The source equations separate into four systems. Within each block, Gaussian elimination of the nine-bit columns gives one independent dependency for every column that reduces to zero. Each such dependency contains its own new column and earlier columns only. They form a basis for the source kernel.

The solver carries the true physical bits, target syndrome and tag of every dependency. A second elimination on the 162 target equations yields pivots and a basis $K_F$ of zero-syndrome dependencies on $F$. For any outside collection of local words, reduction against these pivots is linear. A nonzero residual forbids a completion. Otherwise the recorded physical bits give one completion on $F$ and adding every subset of $K_F$ gives precisely all completions. Toggling basis element $\operatorname{ctz}(j)$ at step $j>0$ visits all subsets in reflected Gray order. The sum of four free-block population counts and the outside cost is the physical weight.

For every $F$ in these orientations all basis tags of $K_F$ vanish. [verify.cpp](verify.cpp) requires this property. [coverage.py](coverage.py) verifies it independently by eliminating raw 324-bit columns from low pivots upward, with the tag bits appended. Consequently skipping a zero projected tag cannot lose a logical word. If there are at most four occupied sources, pad them to $F$ and this same test excludes every nontrivial word. The dimensions for each sector are

| Dimension | 0 | 3 | 6 | 9 | 12 |
|---|---:|---:|---:|---:|---:|
| Four-subsets | 1,430 | 1,069 | 497 | 51 | 13 |

## 4. Why all larger supports are tested

Let $s$ be the number of occupied sources. For $5\le s\le9$ take the four largest degrees as free, with any tie choice. Such an $F$ occurs in the enumeration. Write the sorted degrees as $d_1\ge\cdots\ge d_s$. The inequalities

$$
j d_j+3(s-j)\le31,\qquad 1\le j\le s
$$

give the componentwise caps below. The implementation may allow extra candidates. Every positive hit still has to pass the exact syndrome, tag and weight tests.

| $s$ | Caps after the four free vertices | How to cover the outside words |
|---|---|---|
| 5 | 6 | Test each singleton. |
| 6 | 5, 5 | Match all pairs of distinct singletons in increasing vertex order. |
| 7 | 5, 4, 4 | Match the largest remaining word against the two others. |
| 8 | 4, 4, 4, 3 | Allow degrees through four for all. Split in vertex order into two pairs. |
| 9 | 3, 3, 3, 3, 3 | Match an arbitrary pair against a triple from a single half of the 14 outside positions. |

For size eight, as the first vertex of the suffix advances, the table holds exactly the pairs ending strictly earlier. For size nine, any five distinct positions include three on the same side of the fixed seven-seven split. We test every such triple and require the pair to be disjoint. Different splits can revisit the same physical support.

For size ten at most one occupied source has degree four, and the rest have degree three. Choose as free the smallest three occupied vertex labels and also the exceptional label if it remains. If none remains exceptional, choose the fourth smallest occupied label. The six outside words all have degree three and all their labels exceed the third free label. In that eligible list, split in vertex order after three. Insert triples as their last label falls strictly below the first query label. Thus every allowed six-set is covered. The chosen four-set is among the 3,060 tested sets. In particular the size-ten rule does not require the four largest degrees to sit at the smallest labels.

The local search recursively visits increasing edge subsets up to size six, continuing even after a zero local syndrome. A separate dynamic program counts zero-syndrome subsets by degree. Every source in both sectors gives 48, 180, 720 and 3,720 words at weights three through six. Independent checks also cover all degree profiles, all 2,002 five-sets in the half split, every prefix/suffix split and all 481,338 ten-set and exceptional-label cases.

## 5. Exact matching and counts

A fixed binary-linear 64-bit fingerprint indexes the projected 162-bit residuals. Equality of true residuals implies equality of fingerprints. All entries in a bucket are retained and all equal-fingerprint entries are visited. Before counting a completion the implementation checks the full projected syndrome and the ten-bit tag. A collision can cost time but cannot suppress a valid match or certify a false one.

Two table positions fit in two 16-bit fields since $14\cdot948<2^{16}$. For triples, each index is below $14\cdot48<2^{10}$. The largest triple table has $\binom{11}{3}48^3=18{,}247{,}680$ entries, well within unsigned 32-bit indexing. All costs and zero tests use integer arithmetic.

The [audit output](trace/quick.txt) sums the exact per-system counters. The first column below includes the padded case. Counts are search occurrences, with possible multiplicities.

| Size | X affine assignments | Z affine assignments | X hits through 31 | Z hits through 31 |
|---:|---:|---:|---:|---:|
| 4 | 0 | 0 | 0 | 0 |
| 5 | 929 | 929 | 0 | 0 |
| 6 | 137,815 | 137,815 | 0 | 0 |
| 7 | 24,348,443 | 24,348,443 | 0 | 0 |
| 8 | 266,541,120 | 266,541,120 | 0 | 0 |
| 9 | 121,546,553 | 114,839,771 | 0 | 0 |
| 10 | 34,798,661 | 27,693,051 | 0 | 0 |
| **Total** | **447,373,521** | **433,561,129** | **0** | **0** |

Each transcript row starts with sector, zero-based index in increasing four-mask order, mask and nullity. Each size from four to ten contributes six integers in order. They give table insertions, probes, completed families with nonzero tag, affine assignments, hits through 31, and occurrences at 32. Sizes six and seven share a singleton table and each reports its size. Each sector has 208 boundary occurrences. This search covers all words through 31 and only a subset of the words at weight 32. No degeneracy count is inferred.

Every logical word through weight 31 would appear in at least one of these branches. None did. This gives both lower bounds and, with the explicit vectors, proves the claim.

# Exact distances for two 864-qubit lifted Tanner codes

Use the two specified entries of the [frozen generator](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L187-L246). For ideal syndrome measurement and physical qubit weight we obtain

| Problem | Entry | $k$ | $d_X$ | $d_Z$ | $d$ |
|---|---:|---:|---:|---:|---:|
| [PC-90105](https://github.com/OpenRSI-Foundation/physics-commons/issues/1182) | 5 | 8 | $\ge32$ | 31 | **31** |
| [PC-90106](https://github.com/OpenRSI-Foundation/physics-commons/issues/1183) | 6 | 16 | 32 | 32 | **32** |

This is a computer-assisted proof for these two finite instances. We leave the separate exact X distance of entry 5 open. The complete calculation can be [repeated offline](README.md).

## 1. Coordinate and input conventions

Write an element of $C_3\times S_3$ as its six images. On $1,2,3$ take the identity or either three-cycle. On $4,5,6$ take any permutation. Sort all 18 tuples lexicographically and number from zero. The product $xy$ first applies $x$, then $y$, as in [OSCAR](https://docs.oscar-system.org/v1.4/Groups/permgroup/). The given cycles generate this group. The transposition $(5\,6)$ and the cycle $(4\,5\,6)$ generate its $S_3$ factor, and cancelling a second-factor cycle from $(1\,3\,2)(4\,5\,6)$ gives the other factor.

Use qubit number $q=18(6i+j)+\operatorname{index}(g)$, with $0\le i<8$, $0\le j<6$. This can be converted to any enumeration in the constructor by replacing each group index by the index of the same permutation. This simultaneously permutes the physical columns and the group coordinate of every row block, preserving weights and CSS membership.

Take the ordered multisets $(A_i)$ and $(B_j)$ and the four local matrices $H_A,G_A,H_B,G_B$ in [instance.py](instance.py). Repeated generators occupy separate positions. [check_source.py](check_source.py) checks these data against the byte-pinned Julia files. The first column permutation is the identity. The second permutation $P$ is $(1,2,4,5,3,6)$ for entry 5 and $(1,2,6,4,5,3)$ for entry 6, both written as **one-based lists of images**. The formula below uses the converted zero-based images.

In each sector a qubit meets two 12-row blocks. For column vectors $u,v$, encode $u\otimes v$ with bit index $3r+t$ for $u_r v_t$. Set $\ell=A_i^{-1}g$ and $r=g B_j$. The checks at $q$ are given by the following two endpoints and labels, with all other entries zero.

| Matrix | Left vertex | Left label | Right vertex | Right label |
|---|---|---|---|---|
| $H_X$ | $g$ | $H_A[:,i]\otimes G_B[:,j]$ | $\ell B_j$ | $H_A[:,i]\otimes G_B[:,P(j)]$ |
| $H_Z$ | $r$ | $G_A[:,i]\otimes H_B[:,P(j)]$ | $\ell$ | $G_A[:,i]\otimes H_B[:,j]$ |

Indeed the [translation matrices](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L158) have their row-$h$ ones in columns $A_i h$ and $h B_j^{-1}$ respectively. Inverting these two column rules gives the endpoint formula. [coverage.py](coverage.py) also constructs every row directly from the forward rules and compares the two constructions. The two matrices have 432 rows each, all of weight 12. Their ranks are both 428 for entry 5 and both 424 for entry 6. The product $H_XH_Z^T$ is zero in each case.

## 2. Upper bounds

The following zero-based supports come from the exhaustive calculation. Each passes the opposite-parity test. In each case adjoining it to the same-type matrix increases the binary rank by one. These checks use the directly constructed rows, independently of the search labels.

**Entry 5, Z, weight 31, augmented rank 429**

```text
54 59 68 82 85 87 162 167 176 190 193 195 468 483 491 500
501 504 514 517 582 589 591 594 599 600 607 608 609 618 622
```

**Entry 6, X, weight 32, augmented rank 425**

```text
126 128 136 137 164 166 198 203 217 220 244 245 255 257 325 328
352 353 363 365 450 452 463 465 498 499 536 537 679 681 787 789
```

**Entry 6, Z, weight 32, augmented rank 425**

```text
46 64 65 83 88 97 154 172 173 191 196 205 295 300 304 371
403 406 408 421 650 655 695 722 730 732 740 768 808 826 835 858
```

## 3. Logical test and elimination

The remaining task is to rule out smaller words. The search limit is 31 for both problems. For X set $(H,S)=(H_Z,H_X)$ and for Z reverse those roles. The test matrix $T$ extends the row space of $H$ to $\ker S$. The generator verifies orthogonality to $S$ and rank $864-\operatorname{rank} S$ for the combined matrix. Thus, on $Hw^T=0$, the $k$-bit tag $Tw^T$ vanishes exactly for $w\in\operatorname{row}S$. No sector or orbit identifications are used.

The right vertices of $H$ are the sources. Each partitions off 48 qubits with distinct nonzero 12-bit labels. The selected qubits there must sum to zero in those twelve rows. Thus every occupied source has degree at least three. Weight is additive over these disjoint blocks, so at most ten sources can be occupied. Nothing is assumed about the number of occupied left vertices.

The algorithm tries every four-subset $F$ of the 18 sources. For those 192 free qubits, eliminate each source's own equations. Every nonpivot column gives a dependency containing that column and earlier columns only. These form a basis for the corresponding local kernel. On these generators, eliminate the 216 remaining target equations, keeping the actual free qubit masks and tags with every row. This gives a projection modulo the free target image and a basis $K_F$ of the full free kernel.

For outside words satisfying their source equations, a nonzero projected target syndrome is impossible to cancel. For a zero residual the projected physical masks give one free completion. All others differ by a unique sum of basis elements in $K_F$. The program traverses those sums by Gray code, toggling the basis vector indexed by the least significant set bit of the step number. Adding the outside cost to the population counts of the four masks gives the actual weight. Zero free words are allowed.

On these instances every $K_F$ has zero tag, tested inside the search and again by a separate low-pivot elimination on the full 432-row syndrome with the tag appended. This proves that the zero-tag shortcut is safe. It also settles the case of at most four occupied sources, by padding with arbitrary unused labels. The maximum observed free nullity is 22.

## 4. Complete outside schedules

Let $s$ be the number of occupied sources. For $5\le s\le9$ use four with largest degrees as $F$. Some enumerated four-set has this property. In decreasing degree order, $j d_j +3(s-j)\le31$. This proves the caps used in the following cover.

| $s$ | Bounds on the outside degrees | Enumeration |
|---|---|---|
| 5 | 6 | Single words through weight 6 |
| 6 | 5, 5 | Two words through weight 5 on distinct sources |
| 7 | 5, 4, 4 | One word through weight 5 against a disjoint pair through weight 4 each |
| 8 | 4, 4, 4, 3 | Allow all four through weight 4, split in increasing vertex order into two pairs |
| 9 | 3, 3, 3, 3, 3 | Match a pair against three positions from a single half of the 14 outside labels |

For size nine at least three of five chosen labels must lie in one seven-element half. Both halves are tried, and the table contains all pairs. Overlapping matches are rejected. For size eight a prefix pair is inserted exactly when its final label precedes the first query label. All increasing four-tuples are included.

For size ten all degrees are three except for at most one four. Choose the first three occupied vertices in increasing label order as free, then take the exceptional vertex if still outside, or the fourth occupied vertex otherwise. All six remaining vertices have labels above the third free label and degree three. On this eligible list, insert triples in order of final label and query all suffix triples starting strictly later. Every possible six-set has the requisite split.

Each local list is generated by increasing edge indices through weight six. Reaching zero local syndrome does not stop the recursion. A separate degree-truncated dynamic program verifies the counts 32, 108, 672 and 3,808 at weights three through six. The cover checker enumerates all degree profiles, all 2,002 five-sets and the 481,338 combinations of a ten-set with no exceptional vertex or one marked vertex.

## 5. Exactness and output

The C++ search uses a fixed linear map from 216-bit residuals to 64 bits as an index. Equal residuals have equal fingerprints, every collision is retained, and all equal-fingerprint records are visited. The full residual is tested before a completion is counted. Both projected tags and residuals combine by XOR. A pair uses two 16-bit fields with indices below $14\cdot812$. A triple uses three 10-bit fields with indices below $14\cdot32$. The largest triple table has $\binom{11}{3}32^3=5{,}406{,}720$ entries. The implementation uses unsigned 64-bit counters for visits and verifies each affine-family increment.

For each of the 3,060 free sets the search records the minimum seen through 32, or 33 as a sentinel, along with one attaining support when available. A sentinel only certifies the exclusion through 31 because the cover is designed for that cutoff. Every recorded support is tested on the original check rows. The transcripts include multiplicity across branches.

| Transcript | Affine assignments | Occurrences through 31 | Minimum through the covered range |
|---|---:|---:|---|
| [5X](5X.txt) | 50,679,144 | 0 | none through 31 |
| [5Z](5Z.txt) | 99,674,192,582 | 2,160 | 31 |
| [6X](6X.txt) | 14,263,886,184 | 0 | none through 31 |
| [6Z](6Z.txt) | 14,311,883,079 | 0 | none through 31 |

In particular, every system in 5Z has recorded minimum at least 31. For the other three sector searches no nontrivial word through 31 occurs. Combining these exclusions with the explicit supports proves the two assertions.

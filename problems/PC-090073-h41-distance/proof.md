# Certified distance bounds for the H41 cyclic lifted product

For [PC-90073](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90073) the new bounds are

$$20\le d_X=d_Z=d\le24.$$

These improve both endpoints of the interval $[14,26]$ given in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141). The exact distance remains open. This is a finite computer-assisted proof, extending the [H33 calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/1724) with a different cyclic filter, different schedules and a new upper witness.

## 1. Checks and witness

Use zero-based indices and $R=\mathbb F_2[x]/(x^{41}-1)$. The involution $a^*$ replaces $x$ by $x^{-1}$. Let $A$ be the three-by-eight matrix whose exponent lists appear in [instance.py](instance.py). For arrays $U\in R^{8\times8}$ and $Y\in R^{3\times3}$, coefficient $t$ of $U_{ji}$ has qubit index $41(8j+i)+t$ and coefficient $t$ of $Y_{rk}$ has index $2624+41(3r+k)+t$. The equations of $H_Z$ are

$$\sum_i A_{ki}U_{ji}=\sum_r A_{rj}^*Y_{rk}=S_{jk}.$$

The equation for coefficient $t$ is row $41(3j+k)+t$. Transposing both arrays and retaining $t$ exchanges $H_Z$ with $H_X$ up to row order. The complete sparse matrices and permutation were verified against the [pinned JSON](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H41-3X8.json). The two check spaces are orthogonal and both have binary rank 984, giving $2993-2\cdot984=1025$ logical qubits.

A new X witness is supported on

    48 73 78 79 95 111 116 120 131 140 141 170
    181 183 185 189 199 243 245 249 299 300 308 324

It has zero $H_Z$ syndrome, and appending it to $H_X$ increases the rank to 985. Its transpose satisfies the corresponding Z conditions. See [instance.txt](instance.txt). The discovery search used randomized information sets. The certificate requires only the two explicit supports and deterministic binary elimination.

### Additional low-weight logical bases

The small upper witness also extends to a low-weight basis of each quotient separately. [orbits.py](orbits.py) reads six explicit weight-24 supports and one weight-25 support from the archived search outputs. For each support in the first 328 coordinates it places a copy in each of the eight light rows and applies all 41 simultaneous rotations within the row's polynomials. The Z list is obtained by transposition. The calculation checks the weights and opposite-check syndromes of every vector.

In each sector the 1,968 weight-24 candidates augment the stabilizer rank from 984 to 2,004. Including the 328 weight-25 candidates raises it to 2,009, the dimension of the full opposite-check kernel. Greedy binary elimination accepting independent representatives in the given order therefore yields a basis of the quotient with **1,020 representatives of weight 24 and five of weight 25**. This also follows directly from [the checked ranks](orbits.txt) and the order of the two lists. The two bases need not be paired in the symplectic sense, and no optimality is claimed for their weights.

It remains to exclude nonzero words of weight at most 19 in $\ker H_Z$. This is stronger than excluding logicals alone. We call $U$ the light part and $Y$ the heavy part.

## 2. Purely light words

When $Y=0$, each of the eight rows of $U$ must obey $Au=0$ independently. It suffices to exclude nonzero classical words on 328 bits through weight 19.

Let $w_i$ be the eight polynomial weights of $u$. Since $A(1)=(I_3\mid0)$, the first three are even. Pick the two largest as free positions $f,g$, preferring lower indices in ties. The other weights are at most six. Any admissible weight pattern through 19 can be padded to total 18 or 19 by increasing the largest weight by an even amount. This preserves the free positions and all exterior weights. Padding is only for scheduling, as the two free polynomials will be solved without weight prescriptions.

[plan.py](plan.py) and [mk.py](mk.py) group the exterior patterns in two disjoint halves with at most seven bits each. A separate [audit](audit.py) checks the schedule using all weak compositions of total at most 19 and the parity restrictions. It also checks disjointness, both free positions and both half sizes.

Write $a_i$ for column $i$ of $A$. For a half $v$ define

$$D(v)=\sum_{i\ne f,g}\det(a_f,a_g,a_i)v_i\in R.$$

If two halves $v,w$ can be completed, $D(v)=D(w)$ by multilinearity in characteristic two. This condition makes sense over the ring even if some minors fail to be units. A nonempty half is enumerated modulo common rotation by keeping a least numerical binary representative for the occupied polynomial of smallest positive weight, preferring the earliest index in ties. Every such polynomial has orbit size 41 because 41 is prime and its weight is between one and six. The other polynomials are enumerated without restrictions. Empty halves are kept once.

The two halves can be rotated independently if every relative offset with matching determinants is subsequently tested. To find such matches quickly, [classical.cpp](classical.cpp) takes the remainder of the 41-bit determinant modulo

$$m=x^{20}+x^{19}+x^{17}+x^{16}+x^{14}+x^{11}+x^{10}+x^9+x^6+x^4+x^3+x+1.$$

The program checks $m\mid x^{41}+1$ and visits every nonzero 20-bit residue in disjoint length-41 orbits of multiplication by $x$. A table records the inverse shift taking each residue to its chosen orbit representative. Applying this shift to the full determinant gives the same key on all rotations. For a zero remainder the least of all 41 full rotations is used. No irreducibility assumption is needed.

The table hashes this key, retaining all colliding items. The short fingerprint may skip a bucket only if its sole entry has a different fingerprint. Every matching key is followed by all 41 rotation tests on the full determinants. For each exact match the 123 syndrome equations are solved on the 82 free bits by binary elimination. Every nullspace combination is traversed by Gray code, and the full weight is tested. Duplicate visits have no effect on exclusion. The [positive control](positive.cpp) tests the witness with a deliberate 17-step rotation in one half and cutoff 24.

## 3. Words with nonempty heavy part

For each row $j$ compute the target triple $S_j$. A dictionary of syndromes under $A$ for light words of weights zero, one or two gives the least such cost, and three is a valid lower bound for an absent syndrome. Thus $|Y|$ plus the eight costs lower-bounds the total weight.

[heavy.cpp](heavy.cpp) first applies this bound directly to every heavy support of weights one through four, modulo a joint rotation making bit zero present in the first occupied heavy polynomial. Other bits are enumerated in increasing order without further symmetry assumptions.

### Weight five

A weight-five $Y$ leaves at most 14 light bits. One of the eight light rows therefore has weight zero or one. If it is a singleton, fix its exponent to zero by rotation. The search tries all eight rows and all eight possible singleton polynomial indices, as well as the empty target.

For a chosen row $j$ each of the three heavy components must map to a specified polynomial by the same 41-by-123 binary map with columns $x^tA_{rj}^*$. For the empty row, zero is the target in all three components. No column is zero, so the only possible component weights are permutations of $(0,0,5)$ or $(0,2,3)$. All zero-sum pairs and triples are listed directly. The zero-sum five-sets are listed exactly once each by matching the syndrome of their first three bits to that of their last two in increasing order.

For a singleton light row of polynomial index $i$, all three targets $A_{ki}$ are nonzero. Every heavy component must then have weight between one and three. The program enumerates each possible support of those sizes and keeps each exact target match. In both cases we test every combination whose heavy weight totals five by the same eight-row bound.

The audit recomputes list counts from the original sparse matrices using syndrome frequencies. For one row map let $n_d(s)$ count $d$-subsets summing to $s$. Then

$$\sum_s n_2(s)n_3(s)=10n_5(0)+360n_3(0).$$

A disjoint matching pair and triple give a zero-sum five-set with ten possible partitions. An intersection of one leaves a zero-sum triple, with three choices for the unshared member of the pair and 120 unused indices for the common bit. An intersection of two would force a zero column. This provides an independent count of the most expensive preimage list.

### Weight at least six

For $|Y|\ge6$, at most 13 light bits are available. If $a\le b\le c$ are the three least light row weights, then $a+b+6c\le13$. The only sorted possibilities are $000,001,002,011,012,111$. For every triple of distinct row indices the program enumerates each permutation of these patterns, rotating an occupied bit to exponent zero in one selected row. All polynomial indices remain available. When a row contains two bits, all distinct pairs are included up to the chosen rotation.

Fix three rows and their light words. For each $k$ the map from the three heavy polynomials $Y_{\cdot k}$ to their three corresponding $S_{jk}$ targets is the same binary matrix of size 123. Every one of the 56 maps has rank at least 120, verified independently from the sparse input. For each $k$ elimination checks consistency and enumerates every affine completion of weight at most 19. For each combined $Y$ of weight between one and 19 the program applies the eight-row cost bound. It may use an even cheaper representation of a selected light row without compromising the bound.

## 4. Reproduction

Run the full command in [README.md](README.md) to repeat both exhaustive searches. [classical.log](classical.log) and [heavy.log](heavy.log) record cumulative counts. [audit.txt](audit.txt) records independent coverage and rank checks. All counts include any repeated visits.

| Check | Count |
|---|---:|
| Admissible light weight patterns | 441,870 |
| Distinct exterior masks including free-pair choice | 53,469 |
| Batches | 4,434 |
| Probes | 14,321,867,392 |
| Insertions | 4,678,913,196 |
| Determinant matches counting shifts | 2,678,248 |
| Consistent systems | 2,678,248 |
| Free assignments | 8,417,200 |
| Direct heavy checks | 23,023,755 |
| Weight-five candidates | 41,255 |
| Triple placements | 193,231,416 |
| Nonempty heavy completions through the cutoff from triple placements | 0 |

No eligible nonzero support through 19 survived. The exchange permutation proves the lower bound for both sectors. The witnesses give the stated upper bound. Neither the search for witnesses nor a replay of counters alone establishes the lower bound.

# Nine occupied left vertices through weight 33

This section uses the same 612-edge data, sectors, logical test rows and cyclic translations as the main proof. The calculation concerns exactly nine occupied left vertices with no restriction on the right count. In both sectors the result is zero nontrivial logicals in this range.

## Coverage

All nine source degrees are at least three. The excess over the minimum sum 27 is at most six. At most six degrees reach four, and if six do so the entire profile is six fours and three threes. First suppose at most five do so. In decreasing order $d_5\le4$ and $d_6\le3$ since $5\cdot5+4\cdot3>33$ and the sixth degree cannot reach four. Choose four highest-degree vertices freely, resolving ties arbitrarily. The cyclic action on four-sets is free because 17 is prime. Thus [nine.cpp](nine.cpp) checks $\binom{17}{4}/17=140$ representative free sets. The remaining five occupied positions among 13 use four degree-three words and one more of degree three or four.

Relabel the 13 exterior positions by $0,\ldots,12$ in increasing order and color them modulo three. For each of the 78 unordered pairs, insert every word pair of degrees $(3,3),(3,4),(4,3)$. Query triples of distinct positions using only degree-three words. Take monochromatic triples and triples with two positions of color $c$ and one of color $c+1\bmod3$.

Every four-set contains such a triple. Three equal colors suffice. In a two-plus-two split one repeated color is the cyclic predecessor of the other. In a two-plus-one-plus-one split the successor of the repeated color occurs. Hence any four exterior threes have a queried triple, and the other two words form an inserted pair. This also covers five threes by designating any four of them. Every match is tested for disjoint positions. The explicit audit checks each five-set and each possible exceptional position.

There are 48 local words of degree three and 180 of degree four per source, checked by an independent syndrome dynamic program. The colors have sizes 5, 4 and 4, giving 112 queried triples. An ordinary system uses
$$
78(48^2+2\cdot48\cdot180)=1,527,552
$$
pair insertions and $112\cdot48^3=12,386,304$ triple queries. 

For the exceptional profile, the fixed list of 25 free masks in the program covers every six-set up to translation. The [audit](nine_audit.py) reads these concrete masks, expands their 425 translations, and for each of the $\binom{17}{6}=12,376$ six-sets checks that at least one of its four-subsets is in the expanded list. Apply this fact to the six degree-four vertices. Taking one such free four-set leaves two fours and three threes. On these 25 systems the program inserts every pair through degree four on both positions and queries every triple of degree-three words. The pair of exterior fours and the triple of remaining threes therefore occur. This larger schedule includes the ordinary one. It makes $78\cdot228^2=4,054,752$ insertions and $286\cdot48^3=31,629,312$ queries per system.

Each stored index is less than $13\cdot228=2964$ and fits in a 16-bit field.

## Reduction and tag filter

At each free source, eliminate the nine local equations using the physical columns. The dependency from each nonpivot column contains its new coordinate and forms, together with the earlier dependencies, a basis of the local kernel. Reduce these bases by the 153 target equations, carrying all physical free masks and two-bit tags through the XORs. Target dependencies give a basis $K$ of the full homogeneous free solutions. Reducing exterior words by the same triangular pivots gives linear residuals, tags and free corrections. A zero total residual is necessary and sufficient for completion. Then the correction plus $K$ is exactly the set of free solutions.

The 64-bit fingerprint is linear, so matching residuals necessarily match fingerprints. Pair chains have separate heads by low 19 fingerprint bits and tag. Each stored pair marks a bit indexed by the high four fingerprint bits and the tag within that bucket. A query tests every marked tag chain for those high bits. If every vector in $K$ has tag zero, it omits only the chain whose tag equals the triple tag. That chain can produce only zero final tag. If any vector in $K$ has nonzero tag, no such omission is made.

All equal fingerprints in the selected chains survive the lookup. A disjoint candidate undergoes a full 153-bit residual test. For each match permitting a nonzero tag, the program visits all $2^{\dim K}$ free assignments in reflected binary Gray order. It tests the actual tag and the outside cost plus the population counts of the four free masks. It permits a free vertex to be unused, which enlarges the search.

## Results and replay

| Sector | Systems | Maximum nullity | Active matches | Assignments | Nonzero tag and weight at most 33 |
|---|---:|---:|---:|---:|---:|
| X | 140 | 9 | 703,673 | 3,072,543 | 0 |
| Z | 140 | 9 | 2,776,803 | 19,005,589 | 0 |

Matches and assignments include repetitions. The program writes per-system records to standard error, each with sector and source side, source count, zero-based index in increasing representative mask order, nullity, active matches, assignments, hits and a diagnostic count at 34. Standard output includes the aggregate insertion and query counts.

Run from the package root after generating `graph612.txt`.

```sh
g++ -std=c++20 -O3 -march=native -fopenmp nine.cpp -o nine
OMP_NUM_THREADS=3 ./nine graph612.txt >nine.repeat 2>nine.raw
cmp nine.repeat nine.txt
LC_ALL=C sort -k1,1 -k3,3n nine.raw | cmp - nine_records.txt
python3 -IS nine_audit.py graph612.txt nine.raw
```

The [audit](nine_audit.py) checks the graph digest, placement schedule, local counts, nullities by direct low-pivot elimination, arithmetic of assignments and totals. With no second argument it reads the shipped [records](nine_records.txt). The exclusion itself uses the C++ search.

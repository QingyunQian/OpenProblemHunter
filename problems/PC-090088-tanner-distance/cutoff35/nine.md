# Nine occupied left vertices through weight 35

This section uses the same 612-edge data, sectors, logical test rows and cyclic translations as the main proof. The calculation concerns exactly nine occupied left vertices with no restriction on the right count. In both sectors the result is zero nontrivial logicals in this range.

## Coverage

All nine source degrees are at least three. The excess over the minimum sum 27 is at most eight. At most eight degrees reach four. First suppose at most five do so. In decreasing order $d_5\le4$ and $d_6\le3$ since $5\cdot5+4\cdot3>35$ and the sixth degree cannot reach four. Choose four highest-degree vertices freely, resolving ties arbitrarily. The cyclic action on four-sets is free because 17 is prime. Thus [nine.cpp](nine.cpp) checks $\binom{17}{4}/17=140$ representative free sets. The remaining five occupied positions among 13 use four degree-three words and one more of degree three or four.

Relabel the 13 exterior positions by $0,\ldots,12$ in increasing order and color them modulo three. For each of the 78 unordered pairs, insert every word pair of degrees $(3,3),(3,4),(4,3)$. Query triples of distinct positions using only degree-three words. Take monochromatic triples and triples with two positions of color $c$ and one of color $c+1\bmod3$.

Every four-set contains such a triple. Three equal colors suffice. In a two-plus-two split one repeated color is the cyclic predecessor of the other. In a two-plus-one-plus-one split the successor of the repeated color occurs. Hence any four exterior threes have a queried triple, and the other two words form an inserted pair. This also covers five threes by designating any four of them. Every match is tested for disjoint positions. The explicit audit checks each five-set and each possible exceptional position.

There are 48 local words of degree three and 180 of degree four per source, checked by an independent syndrome dynamic program. The colors have sizes 5, 4 and 4, giving 112 queried triples. An ordinary system uses
$$
78(48^2+2\cdot48\cdot180)=1,527,552
$$
pair insertions and $112\cdot48^3=12,386,304$ triple queries. 

Now suppose exactly six vertices have degree at least four. Since their six units of excess leave at most two more, at most two vertices have degree above four. Mark two of the six, including all vertices of degree above four and padding arbitrarily. The 79 free masks in the program cover every such pair-marked six-set up to translation. The [audit](nine_audit.py) expands these 79 masks to 1,343 translates and checks for each six-set that the four-subsets in this list cover all 15 choices of marked pair. This tests $15\binom{17}{6}=185{,}640$ placements. Taking a covered four-set containing the marked pair leaves two fours and three threes. On these 79 systems the program inserts every pair through degree four on both positions and queries every triple of degree-three words. The pair of exterior fours and the triple of remaining threes therefore occur. This larger schedule includes the ordinary one. Before any additional queries it makes $78\cdot228^2=4,054,752$ insertions and $286\cdot48^3=31,629,312$ queries per system.

If seven vertices have degree at least four, at most one has degree five and none has higher degree. Mark the degree-five vertex if present or any of the seven otherwise. The program lists 98 pairs $(F,j)$ with $F$ among the 79 free masks above and $j$ an exterior vertex in the original numbering. Every seven-set contains a translate of one of the five-sets $F\cup\{j\}$ with the mark in the translate of $F$. The audit verifies all $7\binom{17}{7}=136{,}136$ such placements. After translating back to $F$, pair the two degree-four vertices outside $F\cup\{j\}$ for insertion. Query the triple formed by the degree-four vertex $j$ and the two degree-three vertices. Each designation adds $\binom{12}{2}\,180\cdot48^2=27{,}371{,}520$ queries.

Finally, when eight vertices have degree at least four, they must all have degree four and the last vertex has degree three. The program lists 57 triples $(F,j,k)$ with $F$ among the same 79 free masks and $j,k$ distinct exterior vertices. Every eight-set contains a translate of some $F\cup\{j,k\}$, verified on all $\binom{17}{8}=24{,}310$ placements. After translating back, pair the two degree-four vertices outside $F\cup\{j,k\}$ for insertion. Query the triple formed by $j,k$ and the remaining degree-three vertex. Each designation adds $11\cdot180^2\cdot48=17{,}107{,}200$ queries.

Each stored index is less than $13\cdot228=2964$ and fits in a 16-bit field.

## Reduction and tag filter

At each free source, eliminate the nine local equations using the physical columns. The dependency from each nonpivot column contains its new coordinate and forms, together with the earlier dependencies, a basis of the local kernel. Reduce these bases by the 153 target equations, carrying all physical free masks and two-bit tags through the XORs. Target dependencies give a basis $K$ of the full homogeneous free solutions. Reducing exterior words by the same triangular pivots gives linear residuals, tags and free corrections. A zero total residual is necessary and sufficient for completion. Then the correction plus $K$ is exactly the set of free solutions.

The 64-bit fingerprint is linear, so matching residuals necessarily match fingerprints. Pair chains have separate heads by low 19 fingerprint bits and tag. Each stored pair marks a bit indexed by the high four fingerprint bits and the tag within that bucket. A query tests every marked tag chain for those high bits. If every vector in $K$ has tag zero, it omits only the chain whose tag equals the triple tag. That chain can produce only zero final tag. If any vector in $K$ has nonzero tag, no such omission is made.

All equal fingerprints in the selected chains survive the lookup. A disjoint candidate undergoes a full 153-bit residual test. For each match permitting a nonzero tag, the program visits all $2^{\dim K}$ free assignments in reflected binary Gray order. It tests the actual tag and the outside cost plus the population counts of the four free masks. It permits a free vertex to be unused, which enlarges the search.

## Results and replay

| Sector | Systems | Maximum nullity | Active matches | Assignments | Nonzero tag and weight at most 35 |
|---|---:|---:|---:|---:|---:|
| X | 140 | 9 | 3,284,399 | 14,349,467 | 0 |
| Z | 140 | 9 | 10,965,671 | 74,668,345 | 0 |

Matches and assignments include repetitions. The program writes per-system records to standard error, each with sector and source side, source count, zero-based index in increasing representative mask order, nullity, active matches, assignments, hits and a diagnostic count at 36. Standard output includes the aggregate insertion and query counts.

Run from the package root after generating `graph612.txt`.

```sh
g++ -std=c++20 -O3 -march=native -fopenmp nine.cpp -o nine
OMP_NUM_THREADS=3 ./nine graph612.txt >nine.repeat 2>nine.raw
cmp nine.repeat nine.txt
LC_ALL=C sort -k1,1 -k3,3n nine.raw | cmp - nine_records.txt
python3 -IS nine_audit.py graph612.txt nine.raw
python3 -IS nine_control.py graph612.txt
```

The [audit](nine_audit.py) checks the graph digest, placement schedule, local counts, nullities by direct low-pivot elimination, arithmetic of assignments and totals. With no second argument it reads the shipped [records](nine_records.txt). The exclusion itself uses the C++ search.

### Positive control

The optional [control](nine_control.py) exercises the new $(4,4,3)$ triple queries with a genuine logical of weight 41. Add zero-based row 275 of $H_Z$ to the original weight-40 Z witness and shift each block cyclically by eleven. The script checks the full syndrome and nonzero tag directly. For free mask 23 the five exterior occupied sites are 7, 8, 9, 10 and 12 with respective weights 4, 4, 4, 3 and 4. A temporary instrumented copy of the search runs this Z system and requires one recovery with the exact exterior words, all four free masks, weight and tag for the query designated at vertices 8 and 9. This does not change the cutoff for the exclusion search.

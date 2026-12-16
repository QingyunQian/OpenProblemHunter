# PC-90085 · Nine, ten and eleven occupied sources

This part of the exclusion tests each CSS sector in both orientations. The source vertices are the left vertices for L and the right vertices for R. All fourteen opposite vertices are allowed. An orientation may therefore catch a logical with more occupied targets than sources.

The graph and logical labels are those supplied by `graph.py` for the length-504 instance. The graph audit checks that each vertex sees 36 distinct nonzero nine-bit columns. Each nonempty local zero-syndrome word thus has weight at least three. On a side with $s$ occupied vertices, a word of weight at most 33 has at most $33-3s$ units above degree three. In particular $s\le11$. Local enumeration finds 48 words of weight three and 180 words of weight four on every source.

## Symmetry and completion

The fourteen permutations preserve both check matrices up to row and column permutations, as verified on the graph, hence preserve weight, zero syndrome and stabilizer membership. The two logical label bits may change under the group action. Only their simultaneous vanishing matters. Enumerating minimum integer masks in each orbit gives 26 representatives of triples, 73 of four-sets, 143 of five-sets, 217 of six-sets and 26 of eleven-sets.

At three free sources $F$, allow all local zero-syndrome words. Source elimination constructs a basis of these local kernels. Eliminating the images of the basis in the 126 target equations produces a linear projection to residual syndromes, with the physical free-source masks and their logical labels carried through every row operation. Dependent images give a basis of the homogeneous completions. For choices on the other sources, the projected sum is zero exactly when free-source completion is possible. The carried masks then give one completion. All others are its translates by the homogeneous basis.

The search splits the other sources into two groups and matches equal projected residues. The implementation uses a deterministic linear 64-bit map of the 126-bit residue to index a chained table. It keeps *every* colliding entry. An auxiliary bit array only skips buckets that cannot contain a qualifying fingerprint and label. A full 126-bit comparison follows each fingerprint match, so the result is independent of the collision rate. A family is skipped if both the particular solution and every homogeneous vector have zero logical label. Otherwise all combinations of the independent homogeneous basis are visited in binary-reflected Gray order. The tested weight is the sum of the external local weights and the popcount of the free-source masks. Allowing an empty local word at a free source can add cases, which is harmless for an exclusion. Counts include overlaps.

## Nine sources

Let $H$ contain all vertices of degree at least four. If fewer than three qualify, add occupied degree-three vertices to reach three. Thus $3\le h=|H|\le6$. At most $6-h$ vertices of $H$ have degree at least five when $h\ge4$. Write an orbit representative of $H$ in increasing order. The table lists free triples by one-based position within that representative.

| $h$ | Representatives | Free triples | Forced weight-four vertices outside $F$ |
|---:|---:|---|---:|
| 3 | 26 | 123 | 0 |
| 4 | 73 | 234, 134, 124 | 1 |
| 5 | 143 | 123, 345 | 2 |
| 6 | 217 | 123 | 3 |

For $h=4$, at least one of positions 1, 2, 3 has degree four, and we can omit that position. For $h=5$ the two choices cover every position of a possible degree-five vertex. For $h=6$ all six have degree four. The program also tests the coverage of all possible exceptional subsets. A second permutation maps each chosen $F$ to its own orbit representative and carries $H$ along with it.

Set $r=h-3$. On the eleven sources outside $F$, the query uses the $r$ forced weight-four words in $H\setminus F$ and the first $3-r$ occupied weight-three sources in the remaining ordered list. Three later weight-three sources must still be available, so the query triples are drawn from the first $8-r$ positions of that list. A common table for each $F$ holds the choices of three weight-three words on any three distinct non-free sources. The lookup enforces disjointness and requires all three table positions to follow the last query triple if there is one. Each sector and orientation therefore uses
$$
26\binom{11}3 48^3=474\,439\,680
$$
insertions and
$$
26\binom83 48^3+3(73)\binom72 180\cdot48^2+
2(143)\binom61 180^2\cdot48+217\cdot180^3
=6\,002\,586\,432
$$
queries.

To bound memory, `nine.cpp` partitions the two groups by the same four bits of their linear fingerprint. The hash of the first two local words determines which bucket of third words completes each requested partition. All sixteen partitions are processed. Within one partition the table is built in decreasing order of first source index. When the last query triple has index $j$, the table contains exactly the triples starting after $j$. With no query triples it contains every triple of positions. The table decoder checks disjointness explicitly.

For this search, the program requires all homogeneous completions at the three free vertices to have zero logical label. The independent `check_high.py` tests that property by direct elimination for all 364 possible free triples, in both sectors and orientations. The qualifying table labels for a query are therefore exactly the three two-bit labels different from the query label. Each inserted fingerprint sets its filter bits in two groups, one per logical bit value. A query takes the bitwise union of the groups with the opposite values at those two positions. Every differing label agrees with at least one of these opposite values, so a true match passes all filter bits. The stored rows are then tested by full fingerprint, label and exact syndrome. The filter admits false positives, which do not change the result.

## Ten sources

At most three vertices have degree above three. Choose any free triple containing them and pad with other occupied sources as needed. Move $F$ to one of its 26 representatives. Seven more sources carry weight-three words. Number the eleven non-free positions from 0 to 10. For each possible fourth occupied position $j=3,\ldots,7$, store all triples of occupied positions before $j$ and query the four positions consisting of $j$ and any three later ones. This covers every seven-set. Per sector and orientation the table sees $26\binom84 48^3=201\,277\,440$ insertions and $26\binom84 48^4=9\,661\,317\,120$ queries.

## Eleven sources

All degrees are three on the chosen side. Move the occupied set to one of its 26 representatives. Free the three largest occupied positions. Store all weight-three combinations on the first four of the eight remaining sources and query all combinations on the last four. Each sector and orientation uses $26\cdot48^4=138\,018\,816$ insertions and as many queries.

## Positive control

The supplied DistQLDPC X witness has right-source degrees $5,4,4,4,4,4,3,3,3$. At weight 34 a six-element $H$ can have one degree-five vertex. This is outside the coverage claim through 33. The optional `positive.cpp` verifies the witness syndrome and label, then runs the same nine-source matching code with an extra choice $F=\{4,5,12\}$ that includes the degree-five vertex. With no other knowledge of the witness edges used to narrow the search, it queries $180^3=5\,832\,000$ combinations, obtains 214 active matches and recovers exactly one weight-34 logical and none through 33. This control checks the projection, partitioned matching and weight tests together.

## Reproduction and credit

Run in the directory containing the source files, with the path to the regenerated graph.

```sh
set -eu
graph=graph504.txt
python3 -IS graph.py "$graph" 504X.txt
python3 -IS check_high.py "$graph" > check_high.new
diff -u check_high.txt check_high.new
for target in nine high; do
    g++ -O3 -march=native -fopenmp -std=c++20 -Wall -Wextra "$target.cpp" -o "$target"
    OMP_NUM_THREADS=2 "./$target" "$graph" > "$target.new" 2> "$target.detail"
    diff -u "$target.txt" "$target.new"
done
g++ -O3 -march=native -fopenmp -std=c++20 -Wall -Wextra positive.cpp -o positive
./positive "$graph" 504X.txt > positive.new
diff -u positive.txt positive.new
```

The independent Python check covers the support placements and logical-label condition. The C++ searches are needed for the exclusion. The integer counters on standard output are independent of thread scheduling. Standard error gives one row per system in completion order, with sector and orientation, size, zero-based orbit index, homogeneous dimension, active matches, assignments, logical assignments through 33, and logical assignments at 34. The last column only checks the visited branches and is not an exhaustive weight-34 search. A nonzero count through 33 aborts the corresponding search.

The graph audit, local enumeration, elimination and completion routines derive from Qingyun Qian's PC-90083/90084 `verify.cpp`, Apache-2.0, [OpenProblemHunter commit 48e1f7f](https://github.com/QingyunQian/OpenProblemHunter/tree/48e1f7f1ee46eab564d5111456bece7ab8d4f82a). The present programs extend the syndrome width, use unrestricted targets, introduce the schedules above and replace matching with a linear fingerprint and exact collision resolution.

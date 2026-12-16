# PC-90088 | Ten occupied left vertices through weight 34

Use the graph and sector convention of the main proof. The left side is the source side in both sectors. Every occupied source has degree at least three. With ten occupied sources the minimum cost is 30, leaving at most four units of excess. Select four occupied sources including every source of degree above three. The six occupied sources outside the selected four must have degree exactly three.

## Covering all four-sets

Translations modulo 17 act on the sites simultaneously and preserve both check spaces. Each orbit of four-sets has length 17 since 17 is prime and no four-set is translation invariant. The $\binom{17}{4}/17=140$ representatives in [schedule.txt](schedule.txt) are the minimum bit masks in their orbits. [schedule.py](schedule.py) lists them by integer rotation. The C++ program independently generates them by applying all permutations of the graph. Translation places the four selected source sites at one of these representatives. The search allows arbitrary local kernel words, even zero, at the four free sites.

## Six exterior sites

[ten.cpp](ten.cpp) uses the elimination, tag and fingerprint tests of the main proof. It enumerates every local degree-three zero sum at each exterior source and checks that there are 48. Number the 13 exterior sites in increasing order from zero. Split the six occupied exterior sites $a<b<c<d<e<f$ into the first and last three. Use two passes.

1. In forward order cover all choices with $c\le5$. Run $d$ from 3 through 10.
2. When $c\ge6$, necessarily $d\ge7$. Reverse the site order by $j\mapsto12-j$. In the new order $c'=12-d\le5$ and $d'=12-c\le6$. Use the same procedure with $d'$ from 3 through 6. Conversely every placement in this pass has original $c\ge6$.

In each pass, before querying the triples starting at $d$, insert all triples ending at $d-1$ when $d\le6$. Thus the table contains exactly the triples ending below $d$ with final index at most 5. All six-site placements occur once. Each word index in the original order is below $13\cdot48=624$, so three indices fit without overlap in three ten-bit fields. For every matching fingerprint the full 153-bit residual is tested. An exact match permits the affine completion test with exterior cost 18 and four free physical masks.

Both passes insert $\binom{6}{3}=20$ site triples each. The first queries $\binom{10}{3}=120$ triples. The second queries $\binom{10}{3}-\binom{6}{3}=100$. Multiplying by $48^3$ local choices and 140 free sets yields 619,315,200 insertions and 3,406,233,600 queries per sector.

## Recorded counts

[ten.txt](ten.txt) records both sector totals. The maximum dimension is the largest number of homogeneous free directions. Active matches count affine families permitting a completion of nonzero tag. The assignment counter sums the sizes of these entire families. The two weight counters count nontrivial words through 34 and at 35, with search multiplicities. The count at 35 is diagnostic because the proof of coverage uses the cutoff 34.

X recorded 427,752 active matches and 2,016,857 assignments. Z recorded 718,937 active matches and 2,924,147 assignments. Neither sector has a hit through 34 or a diagnostic hit at 35. This excludes any nontrivial word of weight at most 34 occupying exactly ten left vertices.

## Replay

Generate the graph as in the main proof. Its SHA-256 must be `fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d`. For an input named `graph612.txt` run

```sh
python3 -IS schedule.py | cmp schedule.txt -
g++ -std=c++20 -O3 -march=native -fopenmp ten.cpp -o ten
OMP_NUM_THREADS=2 ./ten graph612.txt > ten.replay 2> ten.raw
cmp ten.replay ten.txt
LC_ALL=C sort -k1,1 -k3,3n ten.raw | cmp - ten.trace
python3 -IS ten_audit.py graph612.txt ten.raw
```

The order of per-system diagnostics on standard error can vary across runs. After sorting, each line of [ten.trace](ten.trace) records the sector and source side, number of occupied sources, zero-based mask index, homogeneous nullity, active matches, assignments, hits through 34 and diagnostic hits at 35. The [audit](ten_audit.py) accepts the graph path and an optional trace path, defaulting to the archived trace. It checks all 2,380 four-sets, all 1,716 exterior placements per system, local counts, nullities by direct physical-column elimination, assignment identities and both totals. The audit alone does not perform the full search.

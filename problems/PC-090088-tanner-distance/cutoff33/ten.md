# PC-90088 | Ten occupied left vertices through weight 33

Use the graph and the sector convention of the main proof. The left side is the source side in both sectors. The minimum occupied degree is three, so ten occupied sources cost at least 30. At weight at most 33, at most three of these sources can have degree above three. Mark three occupied sources including all such exceptions.

## Covering the marked triple

Seek four free sources containing the marked triple and contained in the occupied ten-set. Translations modulo 17 act on every site simultaneously and preserve both check spaces. The 86 masks in [schedule.txt](schedule.txt) suffice up to translation.

For a given marked triple, 14 vertices remain and seven of them must be occupied. If at least eight of the fourteen extend the marked triple to an allowed free set, one extension is necessarily occupied. The C++ program checks this lower bound directly on all 680 marked triples, taking the union of all possible fourth vertices from the 17 translations of each allowed mask. Translate the chosen free set back to its representative. All six occupied vertices outside it have degree three.

To construct the schedule, [schedule.py](schedule.py) starts with all 140 four-set representatives. It considers representatives for deletion in increasing mask order. Each triple and each four-set has 17 distinct translates. Thus for a four-set representative $F$, the number of ways any fixed triple $T$ can be extended to a translate of $F$ equals the number of three-element subsets of $F$ in the orbit of $T$. The script counts these multiplicities and deletes $F$ whenever the deletion leaves at most six removed extensions in every triple orbit. The search uses the checked coverage property alone.

## Search and counts

[ten.cpp](ten.cpp) uses the exact elimination, tag and fingerprint tests of the main proof. It enumerates and checks the number of weight-three local zero sums at each outside position, finding 48. Number the 13 outside positions in increasing order starting at zero. Split six occupied positions $a<b<c<d<e<f$ into the first and last three. Before querying triples starting at $d$, append all triples ending at $d-1$. The table then contains all triples ending before $d$ and covers every placement. Each insertion or query uses three indices below $13\cdot48=624$, packed without overlap in three ten-bit fields. The six words have total weight 18. Each complete match leads to the affine completion test with four free sources, allowing unrestricted local weights there.

There are $86\binom{10}{3}48^3=1,141,309,440$ insertions and the same number of queries per sector. [ten.txt](ten.txt) records both sector totals. The maximum dimension is the maximum number of homogeneous free directions. The active-match counter counts affine families for which some completion has nonzero tag. The assignment counter sums the sizes of these entire families. The two weight counters count nontrivial words through 33 and at 34, with search multiplicities. Both counters vanish in both sectors. X has 169,180 active matches and 1,306,988 assignments. Z has 78,723 active matches and 230,196 assignments. Thus no nontrivial word of weight at most 33 occupies exactly ten left vertices. Weight 34 is a diagnostic since the proof of coverage uses the cutoff 33.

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

The order of per-system diagnostics on standard error can vary across runs. After sorting, each line of [ten.trace](ten.trace) records the sector and source side, number of occupied sources, zero-based mask index, homogeneous nullity, active matches, assignments, hits through 33 and diagnostic hits at 34. The [audit](ten_audit.py) accepts the graph path and an optional trace path, defaulting to the archived trace. It checks all 2,333,760 placements of a marked triple in a ten-set, the 1716 exterior placements per system, local counts, nullities by direct physical-column elimination, assignment identities and both totals. The audit alone does not perform the full search.

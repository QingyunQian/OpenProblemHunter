# PC-90088 | Ten occupied left vertices through weight 35

Use [the weight-34 branch](ten.md) and its input graph. At cutoff 35 the total excess of the ten left degrees above three is at most five. Let $h$ count degrees greater than three. This gives two exhaustive cases.

## At most four exceptional sites

The [four-site program](ten.cpp) checks every four-set up to simultaneous translation, with arbitrary local words on those sites. If $h\le4$, choose four occupied sites containing the exceptional sites. All six other occupied sites have degree three. The program enumerates these exterior choices and their affine completions without any restriction on free weight. The column `at_or_below` records logicals through 34 and `next_weight` records logicals of weight 35. Both vanish in every system of [ten.trace](ten.trace). This extends that search to 35 for this case.

## Five exceptional sites

If $h=5$, five sources have degree four and five have degree three. The weight is exactly 35. [ten_five.cpp](ten_five.cpp) uses all $\binom{17}{5}/17=364$ representatives of the five high-degree sites. As before, translation orbits have length 17. At each of the five sites impose the nine local equations and one additional equation requiring even weight. This linear relaxation contains all degree-four choices. The local system has rank ten on 36 bits. Full target elimination and tag propagation are as in the four-site proof, now carrying five physical masks. In particular, when a homogeneous kernel direction has nonzero tag, a zero tag on the particular solution cannot exclude the whole family.

Number the 12 exterior positions in increasing order. Insert all pairs of positions and query triples lying entirely within the first six or entirely within the last six. At least three of the five occupied positions lie in one half. The other two form an inserted pair. The lookup rejects any overlap and checks the full 153-bit residual after matching by linear fingerprint. Each exterior position has 48 local degree-three words. The pair's two indices each require less than 16 bits. Per sector the totals are

$$
364\binom{12}{2}48^2=55,351,296 \quad\text{insertions},\qquad
364\cdot2\binom{6}{3}48^3=1,610,219,520 \quad\text{queries}.
$$

For every exact match whose tag can be nonzero, the program visits all choices of the homogeneous directions in reflected Gray order. A hit requires nonzero tag, weight 35 and exactly four bits in each of the five physical masks. The five exterior words contribute the other 15 bits. In [ten_five.txt](ten_five.txt) the column `at_or_below` counts these exact-profile hits. The diagnostic at 36 must vanish by parity, since the five free words have even weight. Matches and assignments include schedule repetitions.

The five-site branch recorded 135,035,133 active matches and 6,614,504,800 assignments for X, and 121,492,367 active matches and 8,288,836,248 assignments for Z. Both sectors had zero exact-profile hits. Combining the two branches excludes every nontrivial word through weight 35 with exactly ten occupied left vertices.

## Replay

First reproduce [ten.md](ten.md), keeping all files from that branch. Then run

```sh
g++ -std=c++20 -O3 -march=native -fopenmp ten_five.cpp -o ten_five
OMP_NUM_THREADS=2 ./ten_five graph612.txt > ten_five.replay 2> ten_five.raw
cmp ten_five.replay ten_five.txt
LC_ALL=C sort -k1,1 -k3,3n ten_five.raw | cmp - ten_five.trace
python3 -IS ten_five_audit.py graph612.txt ten_five.raw
g++ -std=c++20 -O3 -march=native ten_five_positive.cpp -o ten_five_positive
./ten_five_positive graph612.txt
```

The per-system [records](ten_five.trace) use the field order of the earlier [records](ten.trace). The [audit](ten_five_audit.py) accepts an optional trace path for the new stage. It checks both weight columns of the earlier stage, all five-set representatives, exterior placements, local ranks, homogeneous nullities by direct elimination of physical columns, assignment identities and totals. It does not rerun the exhaustive search.

The [positive controls](ten_five_positive.cpp) check an explicit weight-35 stabilizer in each sector by verifying the two syndromes, zero original tag and required degree profile. Toggling one tag bit in memory then makes the test word detectable. Each control runs the search on the appropriate representative and requires a hit. The X and Z controls return 171 and 78 hits, respectively, including multiplicities. These modified tags do not enter either exclusion run.

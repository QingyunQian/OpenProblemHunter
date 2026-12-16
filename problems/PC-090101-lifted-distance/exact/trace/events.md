# Selected redacted development events

This is a curated record of commands and observed outputs from the work on this instance. The timestamps are UTC on 2026-12-16, rounded to minutes. Private paths, account details, unrelated tasks and terminal identifiers are omitted. This selection does not contain a native export of the complete session.

## 17:26–17:30 · Input and planning

GitHub search for `"PC-90101"` returned the [case 7 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186). Read the earlier local four-source proof and two supports. The earlier output said `X through 32 excluded, parity excludes 33` and the same for Z. Read the local matrices and the second permutation. Checked the five-source nullities with the full column system, attaching the tag above bit 431. The important entries in the histogram of (nullity, nonzero kernel tag) were

```text
X right ((7, True), 1)
Z right ((9, True), 1)
```

This ruled out simply asserting that every free dependency has zero tag.

## 17:33–17:42 · Matching experiments

Compiled [initial.cpp](initial.cpp) and ran both sectors with ten OpenMP threads. The initial solver did separate chained lookups. A profile of the last Z mask showed the high cost of the large groups. In a diagnostic partition before ordering, disjointness and tag checks, counting equal 32-bit fingerprints on the four-word stage gave

```text
1078000 1078000 hits 716961801 peak 26790
```

The first bucket implementation retained long same-tag chains. The [revised program](../tag.cpp) groups equal keys and tags. For a free kernel with all tags zero, it skips the whole equal-tag chain. For each sector the first five records were compared to the initial version by `cmp` on both machines, with outputs `X matched` and `Z matched`. The initial searches had reported 1,450 and 350 completed systems when stopped. Their partial output is not used for the lower bound. The final source uses an explicit tie break for equal-weight kernel directions.

## 17:42–17:46 · Exhaustion

The full new builds used `g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp tag.cpp -o exhaust`. The [X progress stream](X36.log) ended at `X 2856 114.912` and the [Z stream](Z36.log) at `Z 2856 101.842`. The outputs are [X36](../X36.txt) and [Z36](../Z36.txt). All raw rows were kept.

## 17:46–17:53 · Checks

- The two [source hash checks](source.txt) matched the frozen input. An independent row construction reproduced all columns. The [audit](../check.txt) located the tag exceptions at indices 1254 and 1952 and verified all 5,250,960 eleven-site tie checks.
- [Positive-control outputs](control.txt) contain the actual supports found at indices 1069 and 2659 with cutoff 38. The driver separately validates their zero syndrome and rank increase.
- The primary binaries were rebuilt on opposite machines using `-D_GLIBCXX_ASSERTIONS`. Both `cmp` runs succeeded. The two SHA-256 outputs in X, Z order were

```text
fa69b1f690309c660a7aaecbc095a7f13b536e6754835e5c8ff5a07b4c44db8c
7ca684d83708d9794a78c09cf0bd041136adeb64cafa09de1a48e5e2a5828551
```

- [alternate.py](../alternate.py) rebuilt the solver with reverse within-block column order, low pivots and a different fingerprint seed. Each comparison returned `All 2856 masks, nullities, tag flags and both family counts per stage agree`. This second program retains the same exterior schedule. The symbolic cover and Python schedule audit remain essential.
- A later issue search located [#1743](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743) with the interval 34 to 38. This exact calculation supplies the missing exclusions at 34 and 36.

# PC-90085 | Computation and replay notes

Work took place on 2026-12-16 UTC in a cloud execution environment using Python 3.12.16 and GCC 14.2.0. All search programs used C++20, optimization, native CPU instructions and OpenMP. The [activity record](trace/activity.jsonl) contains selected public tool actions and outputs. It is a curated log, without a native export of the full agent session.

## Inputs

Downloaded the pinned DistQLDPC data via the GitHub connector. The two raw matrix files each had 254,016 bytes. The 878-byte GH-146 X witness file had SHA-256 `1f3134738b57349d2736fdfed4b86edfd61bd5fc1ca5c0f1a205c1bade1e7d44`. The search used a graph generated from sparse row lists. The offline distribution reconstructs the numerical data algebraically. An initial transposition of two right-label factors was caught by the Hx hash test and corrected to the values in the direct input. The final graph matches the original graph byte for byte, digest `94b3c1a29b3adde629bea0ae6e117551a052bc5109efd308e1b68f63a4519cee`. Every sector uses this same graph file.

## Development and corrections

- The early search was derived from the two smaller Tanner instances credited in [NOTICE](NOTICE). The first version used a 64-bit degree ordering mask. At size five, the maximum bit index is 69, making some shifts undefined. The corrected `early.cpp` uses unsigned 128-bit ordering. A separate size-five run and then a complete four-thread rerun of sizes four through seven used that correction. Only the corrected full run supplies the final counts.
- For size eight the middle search stores two-word table entries by pointer and leaves four sources free. The flipped orientation only needs a seven-vertex target since ties are already included in the other direction. Per-row elapsed times are in [middle.log](trace/middle.log).
- The large-support search uses three free vertices and permits all fourteen targets. The size-ten and size-eleven run used two threads from 10:42:45 to 10:46:31. The nine-source calculation required a separate partitioned fingerprint table and ran on two threads from 10:53:20 to 10:55:55. Their detailed records are [trace.txt](trace/trace.txt) and [nine-trace.txt](trace/nine-trace.txt). The independent tag and schedule checks in [check_high.txt](check_high.txt) cover all 364 triples in every orientation.
- The separate weight-34 positive control checks an extra nine-source branch containing a degree-five source. It found one nonzero-tag assignment of weight 34 in 5,832,000 queries. That added branch is outside the search through 33.
- The [small coverage check](check_small.txt) enumerated all 121 ordered side-count pairs, all 1,609 sorted degree profiles in sizes five through eight, and every required target orbit. The [corrected run](trace/early.log) records per-row timings. The recorded output audit checks the four sets of final integer counters and recalculates the totals from all 312 individual large-support systems.

## Commands

These are replay commands normalized to the distribution filenames. The original runs of the search executables were separate. The launcher reproduces the same steps in a temporary directory.

```sh
set -eu
python3 -IS graph.py graph504.txt 504X.txt
python3 -IS check_small.py graph504.txt
python3 -IS check_high.py graph504.txt
for name in early middle nine high positive; do
    g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra "$name.cpp" -o "$name"
done
OMP_NUM_THREADS=4 ./early graph504.txt 4 7 XZ
OMP_NUM_THREADS=2 ./middle graph504.txt 8 8 XZ
OMP_NUM_THREADS=2 ./nine graph504.txt
OMP_NUM_THREADS=2 ./high graph504.txt
./positive graph504.txt 504X.txt
python3 -IS verify.py --quick
python3 -IS audit_transcripts.py
```

All thirty exclusion rows have zero hits at or below weight 33. The precise sector counts and coverage argument appear in [proof.md](proof.md). A full fresh run via `python3 -IS verify.py` also compares every line of deterministic output against the saved transcripts. A quick audit cannot substitute for the computational enumeration.

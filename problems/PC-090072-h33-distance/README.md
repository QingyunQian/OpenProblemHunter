# PC-90072 · Exact distance 18 for the H33 lifted product

**Result.** The fixed [[2970,1188]] code has $d_X=d_Z=d=18$. Each nonzero kernel word in either sector has weight at least 18. This closes the interval $13\le d\le18$ in the [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1139). This is a computational proof for expert review.

[PDF](PC-90072.pdf) · [Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90072) · [Pinned source arrays](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H33-3X9.json) · [Research notes](log.md) · [Development records](trace/README.md)

## Reproduction

Use Linux with Python 3.10 or newer, g++ with C++20 and unsigned 128-bit arithmetic, plus standard shell tools and sha256sum. No external packages, previous bound, rank oracle, solver or network connection is needed. Assertions must remain enabled.

    sh run.sh --quick
    sh run.sh

The quick run regenerates the data, checks the witnesses, validates every weight-pattern schedule and triple rank, repeats the heavy search and a positive control, and checks the archived classical counters. The full run also repeats all 4,487,023,608 classical placement queries. Allow several minutes and approximately 750 MiB of memory on one CPU core. A full pass ends with “PASS d_X = d_Z = d = 18”.

To compare to a downloaded pinned JSON file, run

    python3 -BIS instance.py /path/to/LS-H33-3X9.json

The compact numerical polynomial matrix in [instance.py](instance.py) regenerates the fixed matrices and the symmetry. Their hashes are checked even without the upstream file. All three sparse arrays and both weights were also compared directly during the original run. The upstream witness is credited to the source file. The programs here were written independently for this calculation. They do not execute the QEDist solver.

## Files

- [instance.py](instance.py) checks matrices, ranks, orthogonality, permutation and witnesses.
- [plan.py](plan.py) and [makeplan.py](makeplan.py) generate the search schedule and both sets of column masks. The split heuristic is followed by an exact coverage assertion.
- [classical.cpp](classical.cpp) performs the two-free-polynomial exclusion with cyclic matching. The columns of [classical.log](classical.log) are the free indices, cumulative batch count, query count, table insertions, determinant matches counting shifts, consistent systems and completions.
- [heavy.cpp](heavy.cpp) checks the remaining supports using three light blocks. Lines in [heavy.log](heavy.log) record the triple, rank, cumulative placements and cumulative candidates. The initial line records direct tests of small heavy supports. Two triples are explicitly skipped and covered combinatorially in the proof.
- [audit.py](audit.py) checks the schedule by enumerating weak compositions independently and computes ranks directly from the sparse rows. [positive.sh](positive.sh) tests one batch at cutoff 18.
- SHA256SUMS covers the entire reproduction package except the checksum file itself.

Prepared for Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou). OpenAI Codex assisted with the source search, algorithm design, code, calculations, cross-checks and writing. The work log is a selected factual record, not a native session export.

## Independent input and coverage check

[Second audit](independent/README.md) reads the public source separately, recomputes sparse checks, ranks, heavy triple coverage and the full enumeration schedule. Its [recorded output](independent/independent.txt) also verifies the positive control. The original public JSON is only needed for this optional check.

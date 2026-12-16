# PC-90073 · H41 distance interval

**Result.** For the fixed [[2993,1025]] cyclic lifted product, $20\le d_X=d_Z=d\le24$. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141) records $14\le d\le26$. These are improved bounds. The exact distance is still open. [Separate logical bases](orbits.py) are also checked in both sectors. Each has 1,020 representatives of weight 24 and five of weight 25.

[Proof](proof.md) · [Witness checks](instance.txt) · [Research log](log.md) · [Pinned H41 data](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H41-3X8.json)

## Reproduction

Use Linux with Python 3.10+, GNU C++20 with unsigned 128-bit integers, sha256sum and standard shell utilities. Keep assertions enabled. One CPU core, 1 GiB of available memory and about 20 minutes suffice on the tested machine.

    sh run.sh --quick
    sh run.sh

Both commands validate the archive, regenerate the two check matrices, verify the explicit paired witnesses, repeat the heavy search, audit every schedule and rank, and run a positive control. The quick run uses archived light-sector counters. **The full run is required to reproduce the lower bound.** It also performs every cyclic lookup, checks every collision, and compares all counters to [classical.log](classical.log).

To compare directly against the downloaded upstream data, run

    python3 -BIS instance.py /path/to/LS-H41-3X8.json

The optional discovery program [stern.cpp](stern.cpp) accepts a reporting threshold, number of iterations and seed. It is separate from the proof. The original run used `./stern 29 2200000 97` after compiling with `g++ -std=c++20 -O3 -march=native stern.cpp -o stern`. The same shuffling implementation is needed to reproduce the order of discoveries. The witness itself can be checked without running this program.

## Transcript guide

- [instance.py](instance.py) generates inputs from the 24 polynomial entries and compares compressed JSON hashes to the pinned source.
- [plan.py](plan.py) and [mk.py](mk.py) generate [plan19.txt](plan19.txt). [audit.py](audit.py) independently checks the resulting coverage by weak compositions, triple ranks and control counts.
- [classical.cpp](classical.cpp) reports the free polynomial pair, then cumulative counts of batches, probes, insertions, determinant matches including rotations, consistent systems and affine assignments.
- [heavy.cpp](heavy.cpp) reports [direct checks and triples](heavy.log). The Five lines give the row index, zero-target pair, triple and five-set counts, and cumulative candidates for weight five. The triple fields are three indices, rank, cumulative placements and cumulative heavy candidates.
- [positive.sh](positive.sh) replaces the cutoff by 24 in a temporary directory and calls the search routines on a prescribed rotated pair of half supports. Every certificate file is listed in SHA256SUMS except the manifest itself.

This work extends Qingyun Qian's [H33 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1724). OpenAI Codex assisted with source retrieval, code changes, witness discovery, numerical checks and writing.

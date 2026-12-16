# PC-90088 · Supplementary distance check through weight 35

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

## Scope and prior result

For the fixed [612-qubit Tanner code](https://github.com/OpenRSI-Foundation/physics-commons/issues/1164), Xinglang Zhang and Zhiqing Cui (@DelicateNorman) reported **$d_Z=40$, $d_X\ge40$, hence $d=40$** in [#1757](https://github.com/OpenRSI-Foundation/physics-commons/issues/1757) before this extension. Their [pinned proof](https://github.com/DelicateNorman/pc-90088/blob/669199deccedcf5c9cceb9346b844e13f895d2e0/proof.md) gives the exclusion through 39 and cites Qian's earlier [partial result #1742](https://github.com/OpenRSI-Foundation/physics-commons/issues/1742).

This supplement cross-checks a limited range using Qian's implementation. We make no priority claim. The calculation here establishes only
$$
d_X\ge36,\qquad 36\le d_Z\le40,\qquad 36\le d\le40 .
$$
It searches through 35 in both sectors and checks two upper witnesses. **Weights 36–39 remain untested by this package.** We have not replayed the full lower-bound search of #1757. The reasoning and code share earlier endpoint methods, so agreement on this range is a partial cross-check.

## Fixed instance and logical criterion

[graph.py](graph.py) reconstructs the binary matrices for TN_612_2_26to40 from their offsets and tensor labels. The resulting files match the frozen SHA-256 digests for [Hx](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hx.txt) and [Hz](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hz.txt). The program checks $H_X H_Z^T=0$ and binary rank 305 for both matrices.

For X put $(H,S)=(H_Z,H_X)$, and interchange them for Z. Two binary test rows $T$ augment $H$ to rank $307=612-\operatorname{rank}S$ while remaining orthogonal to $S$. The augmented kernel contains $\operatorname{row} S$ and has the same dimension. Hence on $\ker H$ the two-bit tag $Tv^T$ vanishes precisely on $\operatorname{row} S$. Testing all nonzero tags covers all logical classes. A nontrivial mixed Pauli has a nontrivial X or Z component of no greater weight, so the two sectors suffice.

Number the columns from zero by $102i+17j+g$ with $0\le i,j<6$ and $0\le g<17$. Their endpoints modulo 17 are $(g,g+A_i+B_j)$ for the X matrix and $(g+B_j,g+A_i)$ for the Z matrix, with $A=(0,8,7,5,2,1)$ and $B=(0,1,3,4,7,9)$. Each endpoint carries a nine-bit label. At any vertex the 36 incident labels are distinct and nonzero, so a nonempty selection with XOR zero has at least three edges. Simultaneous cyclic translation preserves both check spaces and weight.

## Coverage and evidence

Use the left endpoints of $H$ as sources in both sectors. The opposite side is unrestricted. Since $12\cdot3=36$, every nonzero candidate of weight at most 35 has between one and eleven occupied sources. The linked arguments give the schedules for each count.

| Occupied sources | Coverage | Summaries and per-system records |
|---|---|---|
| 1–7 | [Free sources and local words](small.md) | [Totals](small.txt) · [records](small.trace) |
| 8 | [Pair schedules including the exterior profile $(5,4,3,3)$](small.md) | [Totals](eight.txt) · [records](eight.trace) |
| 9 | [Marked subsets and triple schedules](nine.md) | [Totals](nine.txt) · [records](nine_records.txt) · [audit](nine_audit.txt) |
| 10, at most four degrees above three | [Four free sites](ten.md), [extension to 35](ten35.md) | [Totals](ten.txt) · [records](ten.trace) |
| 10, five degrees above three | [Five even-weight free sites](ten35.md) | [Totals](ten_five.txt) · [records](ten_five.trace) |
| 11 | [Pair-marked covers and row or column modes](eleven.md) | [Totals](eleven.txt) · [records](eleven.trace) |

Each search solves the free-source equations by binary elimination, retaining the physical correction masks and logical tags. The matching tables preserve collisions and each candidate must pass a full 153-bit target test. For each solvable family that can have a nonzero tag the program visits every affine completion and tests the physical weight. Counts may include repeated coverage.

One ten-source program retains its cutoff-34 output format. It counts weight 35 separately. For at most four source degrees above three its enumeration covers that weight too, and both counters vanish. The second ten-source program covers the remaining profile of five fours and five threes. [totals.py](totals.py) accounts for these conventions in the [combined totals](totals.txt).

## Upper witnesses and controls

[check_pair.py](check_pair.py) checks the [DistQLDPC GH-146 Z witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_612_2_26to40.Z.w40.txt) and the second Z support of [Zhang and Cui](https://github.com/DelicateNorman/pc-90088/blob/669199deccedcf5c9cceb9346b844e13f895d2e0/proof.md). Both have weight 40, zero X syndrome and augmented Z rank 306. Their 34 distinct cyclic translates form two disjoint orbits in one nonzero Z coset. The [output](result.txt) exhibits Z rows whose XOR is the weight-76 difference of the original supports.

Two separate positive controls test selected search paths. The [nine-source control](nine_control.py) recovers an exact weight-41 Z logical derived from the GH-146 witness, as recorded in [its output](nine_control.txt). The [ten-source control](ten_five_positive.cpp) starts with sector-specific weight-35 stabilizers, verifies their original zero tags, then toggles one tag bit in temporary data and [detects them](ten_five_positive.txt). Neither control changes the graph used for the exclusion.

## Offline reproduction

Run from this directory on Linux with Python 3.10 or later and GNU coreutils. Controls and full searches also need GNU C++20. Full searches require OpenMP. Keep assertions enabled. The scripts use temporary scratch space and need no network or third-party Python packages.

```sh
sh run.sh quick
sh run.sh controls
OMP_NUM_THREADS=2 sh run.sh full
```

The quick mode verifies checksums, the matrices, upper witnesses, schedules, ranks and archived records. Controls mode also compiles and runs both positive tests. Full mode additionally repeats all six searches and compares summaries and sorted system records. Only full mode recomputes the exclusion. See the [development log](log.md), [NOTICE](NOTICE) and [LICENSE](LICENSE). Original source code is under Apache-2.0 and original writing and results under CC BY 4.0.

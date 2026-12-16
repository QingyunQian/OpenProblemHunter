# PC-90088 · Distance of the [[612,2]] Tanner code is at least 34

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

For the [fixed TN_612_2 problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1164) this computer-assisted exclusion gives
$$
d_X\ge34,\qquad 34\le d_Z\le40,\qquad 34\le d\le40.
$$
This improves the [earlier lower bound of 31](https://github.com/QingyunQian/OpenProblemHunter/tree/6ffa05b0a2493d37f352c08a9a1fbec950a56694/problems/PC-090088-tanner-distance). The exact distance remains open. The proof recomputes every required lighter case. It makes no assumption about the numerical lower bound in the catalogue.

## Fixed code and logical test

[graph.py](graph.py) reconstructs the two binary matrices from the frozen [X](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hx.txt) and [Z](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hz.txt) parameters and verifies the original SHA-256 digests. It checks CSS commutation, both ranks 305, and the published [GH-146 weight-40 Z witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_612_2_26to40.Z.w40.txt) by testing the X syndrome and the augmented Z rank 306.

For logical X put $(H,S)=(H_Z,H_X)$, and reverse for Z. Two binary rows $T$ augment $H$ to rank $307=612-\operatorname{rank}(S)$ while remaining orthogonal to $S$. For any word with zero $H$ syndrome the two-bit tag $Tv^T$ is zero precisely on $\operatorname{row}S$. The search therefore tests all logical combinations. There is no prescribed logical basis element.

Qubit $102i+17j+g$ has endpoints $(g,g+A_i+B_j)$ in the X matrix and $(g+B_j,g+A_i)$ in the Z matrix, modulo 17. Here $0\le i,j<6$, $0\le g<17$, $A=(0,8,7,5,2,1)$ and $B=(0,1,3,4,7,9)$. Use the nine-bit tensor labels in [graph.py](graph.py) at these endpoints. Simultaneous translation of the two endpoints and $g$ preserves both check spaces and physical weight. At an occupied endpoint at least three distinct labels must be selected to XOR to zero because all 36 labels there are nonzero and distinct.

## Complete coverage

Use the left endpoints as sources. The opposite side is unrestricted. There are at most eleven occupied left vertices at weight at most 33. Each branch solves the free-source systems by binary elimination while retaining physical masks and tags. The matching tables index linear fingerprints of residual syndromes, retain colliding candidates, and test equality on all 153 target bits. For every solvable family admitting a nonzero tag the programs test each affine completion by its actual weight. The detailed coverage arguments and per-sector records follow.

| Occupied left vertices | Proof | Records |
|---|---|---|
| 1–7 | [Four free vertices and exceptional degree patterns](small.md) | [Summary](small.txt) · [systems](small.trace) |
| 8 | [Ordered pairs of local words](small.md) | [Summary](eight.txt) · [systems](eight.trace) |
| 9 | [Three-color triple schedule and 25 additional pair schedules](nine.md) | [Summary](nine.txt) · [systems](nine_records.txt) |
| 10 | [Cover of all marked triples by 86 masks](ten.md) | [Summary](ten.txt) · [systems](ten.trace) |
| 11 | [Five distinguished sites, row and column restrictions](eleven.md) | [Summary](eleven.txt) · [systems](eleven.trace) |

All five searches have zero nontrivial hits at or below 33 in both sectors. The next-weight columns in the output are diagnostic. The proof makes no exclusion at weight 34.

## Reproduction

From this directory run on Linux with Python 3.10+, GNU C++20, OpenMP and GNU coreutils. No network or extra Python packages are needed. Keep assertions enabled.

```sh
sh run.sh quick
OMP_NUM_THREADS=2 sh run.sh full
```

The quick command checks the matrices, witness, schedules, dimensions and records. Only the full command recompiles the solvers and repeats every search, comparing the summaries and the individual system records after sorting. All scratch outputs use a temporary directory. See the [work log](log.md), [NOTICE](NOTICE) and [LICENSE](LICENSE). Original code is under Apache-2.0, original text and results under CC BY 4.0.

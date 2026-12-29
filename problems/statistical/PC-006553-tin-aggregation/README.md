# PC-6553 · Tin coalescence in a row fails a two-dimensional orientation test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6553) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12094#issuecomment-8175695664) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a71629de6da07f0ec2179e7a4c1b4d59d3a70573/problems/statistical/PC-006553-tin-aggregation)

**Partial result.** For a one-dimensional row of identical filaments, constant mean reduction can coexist with changing count dispersion. A matched 1/2 interface-opening probability gives 0.0000153 of row aggregates above area 16 in one cycle, versus 0.07560 ± 0.00060 for orientation-controlled merging on 256² hexagonal grains. Independent interfaces in the plane put about 98% of the area in one domain.

The row law is a limiting model. Alternative planar kinetics and reported electroplated-film fit shapes challenge its applicability. These results do not identify the physical aggregation process or the experimental asymptotic tail.

## Revision

Credited classical random fragmentation. Compared the prediction with dependent orientation kinetics in the plane and reported film fit parameters, including the modified lognormal shape.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
python3 -B test2d.py
```

[Output](verification_output.txt). The second program compares two planar kinetics on three sizes and integrates median-aligned diameter laws. The first checks the row calculation and shared environmental variation.

## Sources

[The statistics of tin whisker diameters versus the underlying film grains](https://arxiv.org/abs/1806.03515) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/statistical/PC-006553-tin-aggregation/sources.md)

The count-pooled row size law is classical random chain fragmentation. See Montroll and Simha, J. Chem. Phys. 8, 721 (1940), and [Matsoukas, Eq. (12)](https://arxiv.org/pdf/2007.01178#page=3). The comparisons below use [Oudat et al., Fig. 4, Table I and Eq. (5)](https://arxiv.org/abs/1806.03515).

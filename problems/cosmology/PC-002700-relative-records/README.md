# PC-2700 · Finite quadratic controls for branch-relative curvature records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002700/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13498#issuecomment-8203973924) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/226051ad5d9fe22edb27a98d4da4a919d1c41ccc/problems/cosmology/PC-002700-relative-records)

**Partial result.** In a regulated existence model, nonnegative quadratic pulses implement the exact curvature-pointer shear with its recoil. A fixed-mass square completion fails, including a zero-gain counterexample. The construction yields conditional readout and compatibility criteria.

Controlled pointers only. The response and noise of actual post-inflationary matter are not derived.

Kuroda, Sano and Yamada already analyze physical matter records. Here I replace the flawed impulse argument by a finite canonical synthesis and separate the readability test from the cosmological interpretation.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SymPy for [exact canonical controls](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002700/)

[Symmetry concern](https://arxiv.org/abs/gr-qc/0508100) · [Nelson and Riedel](https://arxiv.org/abs/1704.00728) · [Kuroda, Sano and Yamada](https://arxiv.org/abs/2610.23999) · [Inflation](https://arxiv.org/abs/0907.5424) · [Linear transfer](https://arxiv.org/abs/astro-ph/9506072)

[Kuroda, Sano and Yamada, introduction and Ref. 1](https://arxiv.org/pdf/2610.23999) for the related photon and dark-matter analysis.

Text and data CC BY 4.0. Code Apache-2.0.

# [PC-8443 · High-harmonic readout of chirality in a two-dimensional topological superconductor](https://openrsi.foundation/openrsi-physics/commons/p/PC-008443/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Separating bulk and edge harmonic dichroism in a chiral superconducting ribbon

**Claim** · full solution

For a finite driven Rashba BdG band, equal peak electric field enhances the third and fifth harmonics for one circular sense, while equal fluence suppresses both senses. Reversing the chiral branch by reversing the Zeeman field interchanges the yields. On a 64 × 32 strip the equal-fluence helicity difference is about 9–10% below the periodic result. Changing only subgap occupations affects the difference by about 2–3%.

Numerical prediction for a specified 100 meV pulse, finite lattice regularization and rigid parent, using the in-pulse normal-emission signal. The correlation with edge direction is conditional on calibration. It is not a unique Majorana signature or a universal material prediction.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6, SciPy 1.15.3 and g++ 13.3 (C++17, one CPU thread). Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Baldelli et al.](https://arxiv.org/abs/2202.03547) treat Majorana strong-field signatures in one dimension. [He, Tanaka and Nagaosa](https://arxiv.org/abs/2106.05246) treat linear local edge optics. [Lysne et al.](https://arxiv.org/abs/2005.14293) analyze spin-orbit harmonic selection rules. The occupied-band check uses [Fukui, Hatsugai and Suzuki](https://arxiv.org/abs/cond-mat/0503172).

Text and data CC BY 4.0. Code Apache-2.0.

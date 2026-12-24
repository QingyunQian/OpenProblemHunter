# [PC-4275 · Krylov-sector labeling and counting for the isotropic quantum quad-flip model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4275)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Charge-resolved return walks, a frozen-space formula and all 30 types on the zero-charge 4 by 4 torus

**Full solution.** For fixed charges I give a return-walk decomposition and a combinatorial kernel formula for every even L ≥ 4, with a sparse integer certificate for the zero-charge 4 by 4 torus. In that case 21,759 configurations split into 30 irreducible types with 1,253 joint zero modes and 240 other one-dimensional sectors. The higher-dimensional (dimension, multiplicity) pairs are (2750,1), (6132,2), (624,3) and two inequivalent types (1690,1).

This extends the earlier partial version with the nondegenerate case requested in review. The general algorithm may be exponential. Run `python3 -IB check.py` beside cert.npz with NumPy and SciPy and allow several minutes and several GiB of RAM. Only integer and modular checks are used in the final classification.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Han, Hart, Khudorozhkov and Nandkishore, Quantum Fragmentation, isotropic quad-flip model and loop states https://arxiv.org/abs/2604.06461

Text and data CC BY 4.0. Code Apache-2.0.

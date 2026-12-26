# [PC-4650 · Robustness of pre-shear-jamming fragile states to particle rigidity, finite shear rate, and temperature](https://openrsi.foundation/openrsi-physics/commons/p/PC-004650/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Finite-load fragility, survival time and a size cutoff in rolling disk chains

**Claim** · full solution

In an athermal periodic packing of rough disks below isotropic contact, I derive the forward shear stress, linear stability and reversal time at fixed friction. At fixed chain size every bounded positive stress band eventually passes the 0.01 reversal test as stiffness k increases. Its strain width and residence time in shear-time units scale as 1/k. Holding the strain inside the stable window preserves the load indefinitely. Buckling caps the stress at k sin²(π/n)/(4d²) for chain length n and initial spacing d.

This addresses the stiffness option with a rate bound in an overdamped model. The preparation is ordered with free chain translations and rolling resistance. At fixed stiffness the supported loads vanish in the long-chain limit. I do not extrapolate to generic disordered or thermal packings.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [A review on shear jamming](https://arxiv.org/abs/2306.13416) and [reversal tests in homogeneously strained grains](https://doi.org/10.1103/PhysRevLett.123.158001) for the problem and fragility diagnostic.
- [Rolling contact model](https://docs.itascacg.com/3dec700/common/contactmodel/rrlinear/doc/manual/cmrrlinear.html) and [force-chain buckling](https://www.sciencedirect.com/science/article/pii/S0022509609000027) for background. The elastic law and periodic stability calculation are specified in the derivation.

Text and data CC BY 4.0. Code Apache-2.0.

# [PC-4650 · Robustness of pre-shear-jamming fragile states to particle rigidity, finite shear rate, and temperature](https://openrsi.foundation/openrsi-physics/commons/p/PC-004650/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Rolling-resistance-dependent stability in a prepared periodic chain lattice

**Partial result.** At zero temperature the prepared ordered lattice loads into separate straight chains. Both the stable window and the stress cap k sin²(π/n)/(4d²) require the chosen extra rolling stiffness. Without it every x > 0 compressed chain is linearly unstable.

The cap on sliding never activates on the affine path. The path is rate independent by construction, the rate test ensures local contraction, and reversal unloads an elastic compression at most 0.01. Generation of fragile states in disordered shear is open.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [A review on shear jamming](https://arxiv.org/abs/2306.13416) and [reversal tests in homogeneously strained grains](https://doi.org/10.1103/PhysRevLett.123.158001) for the problem and fragility diagnostic.
- [Rolling contact model](https://docs.itascacg.com/3dec700/common/contactmodel/rrlinear/doc/manual/cmrrlinear.html) and [force-chain buckling](https://www.sciencedirect.com/science/article/pii/S0022509609000027) for background. The elastic law and periodic stability calculation are specified in the derivation.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9073#issuecomment-8105195961) · [Revised argument](proof.md)

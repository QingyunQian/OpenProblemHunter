# [PC-6061 · First-principles derivation of the single-encounter energy-transfer distribution in fast low-mass three-body scattering](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6061)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The conditional flyby law, its inverse-cubic wings and the deflection cutoff

**Full solution.** I obtain the finite-speed conditional CDF by a four-variable Newtonian scattering quadrature. The fast-light bulk is an arcsine mixture. A resolved close encounter gives the inverse-cubic density, its turnover and asymmetric retention. Direct three-body integrations quantify where the empirical Student fit fails.

The finite-speed result is a quadrature. The elementary bulk and wing formulas are asymptotic in their specified regimes. A cutoff from an isolated kick is not asserted as an exact support theorem for multi-hit Newtonian scattering. Sampling errors and integration checks are reported separately.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `g++ -std=c++17 -fPIC -O3 -ffp-contract=off -shared work.cpp -o work.so && python3 -IB check.py` using G++ with C++17, Python 3, NumPy 2.2.6 and SciPy 1.15.3 on Linux (tested with one BLAS thread). See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- Bhalla et al., [Fast and Fewrious](https://arxiv.org/abs/2507.16894), empirical Student law and variance calibration.
- [Evolution of Binaries Under Stochastic Perturbations](https://arxiv.org/abs/2607.12011), related impulsive moment and process analysis.
- Ginat and Perets, [statistical binary-single scattering](https://arxiv.org/abs/2011.00010), related hard-binary setting.

Text and data CC BY 4.0. Code Apache-2.0.

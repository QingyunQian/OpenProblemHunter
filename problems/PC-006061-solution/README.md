# [PC-6061 · First-principles derivation of the single-encounter energy-transfer distribution in fast low-mass three-body scattering](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6061)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The conditional flyby law, its inverse-cubic wings and the deflection cutoff

**Full solution.** The exact conditional law is a four-variable scattering quadrature. I derive its fast-light bulk, a disk reduction and the logarithmic correction to the inverse-cubic wings of the linear impulse model. Resolving the close scattering gives the sign asymmetry, turnover and a matched second moment with disruption selection. One million direct Newtonian proposals in five regimes show where the Student fit loses accuracy.

The disk expansion is an asymptotic theorem for the straight kick. The deflection and turnover model, including its second moment, is a matched approximation tested against the Newtonian flow. The isolated-kick lower endpoint need not bound multiple-hit events. Sampling and integration errors are treated separately.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `g++ -std=c++17 -fPIC -O3 -ffp-contract=off -shared work.cpp -o work.so && python3 -IB check.py` using G++ with C++17, Python 3, NumPy 2.2.6 and SciPy 1.15.3 on Linux (tested with one BLAS thread). See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- Bhalla et al., [Fast and Fewrious](https://arxiv.org/abs/2507.16894), empirical Student law and variance calibration.
- [Evolution of Binaries Under Stochastic Perturbations](https://arxiv.org/abs/2607.12011), related impulsive moment and process analysis.
- Ginat and Perets, [statistical binary-single scattering](https://arxiv.org/abs/2011.00010), related hard-binary setting.

Text and data CC BY 4.0. Code Apache-2.0.

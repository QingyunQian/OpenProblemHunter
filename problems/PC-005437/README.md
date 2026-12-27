# PC-5437 · Replica covariance with sector-normalized state collisions and finite spherical tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5437) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

For the Gaussian one-step saddle the thermal contribution is the identical-pair inverse entry minus the four-distinct-replica entry. The latter splits according to the probability of redrawing a state pair. In the high sector conditioning inside each sample gives collision probability 1 minus m/2. The low sector involves a different normalized weight moment.

Gives the continued inverse and sector dictionary and tests both sectors at two sizes in the Gaussian cubic model. Includes a distinction between a fixed block pattern and a normalized Gibbs redraw.

Partial result. The prediction uses a fixed-breakpoint Gaussian marking assumption. The finite equilibrium sampler shows substantial high-sector and threshold dependence. These data do not establish asymptotic agreement.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy, SciPy and a C++17 compiler.

## References

[Equilibrium fluctuations in mean-field disordered models](https://arxiv.org/abs/2202.07560).

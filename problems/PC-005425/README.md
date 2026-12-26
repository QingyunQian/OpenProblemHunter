# PC-5425 · Reciprocity selects a seventh-power Janus recoil and a finite-size crossover kernel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5425) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The leading generic quadratic force is proportional to radius to power seven, with coefficient 1/(27 pi) in the stated convention. Integrating the finite-size kernel for dispersive silica and gold gives a decade exponent 4.854 in this approximation.

A static response formula at regular fixed contrasts, an independent resolution of the dilute powers and a finite-radius calculation using the same optical functions at both sizes.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Quadratures](trace/check.txt).

Partial for general fixed materials. The integrated static expansion requires a regularity assumption. The quadratic calculation cannot predict strong-contrast gold or replace full electromagnetic simulation.

## Sources

[Müller and Krüger, Eq. 16](https://arxiv.org/abs/1510.08376), [Milton et al., Sec. V](https://arxiv.org/abs/2405.15061), [Reid et al., Eq. 15 and Fig. 3](https://arxiv.org/abs/1708.01985), [silica fit, Table 3](https://doi.org/10.3390/nano11010120).

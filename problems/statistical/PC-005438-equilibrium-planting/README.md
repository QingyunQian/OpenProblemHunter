# PC-5438 · Equilibrium planting leaves the ROM susceptibility scatter unchanged

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005438/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

At fixed eigenvalue statistics a single planted Ising reference, followed by an explicit tilted-Haar draw, has exactly the same law as the jointly annealed reference and frame. Both reported overlap-conditioned susceptibility branches are invariant under this change at every finite system size. A separate constrained-overlap calculation compares branch splits to the temperature response over the same overlap step. This normalization gives overlapping values for the two models.

Run `python3 -B verify.py` with NumPy and SciPy. This enumerates a finite gauge orbit, checks a full-Haar energy integral against an independent special-function expression, verifies the derivative of the overlap-source map, and compares fixed-overlap and temperature responses. No external files are needed.

## Sources and scope

- [G. Folena et al., Equilibrium Fluctuations in Mean-field Disordered Models](https://arxiv.org/pdf/2202.07560). Figs. 10 and 13, the spherical model in Sec. V, and the ROM overlap action, Ising trace and preparation in Sec. VI.
- [The role of the interaction matrix in mean-field spin glasses](https://arxiv.org/pdf/cond-mat/0211695). Spectral construction and mean-field action of Ising spin glasses with orthogonally invariant interactions.

Text and data CC BY 4.0. Code Apache-2.0.

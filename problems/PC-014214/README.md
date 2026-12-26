# PC-14214 · A centered unitary echo bounds both OTO coefficients under static matching

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14214) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The real connected fourth variation of a two-profile contour echo is exactly minus half the thermal variance of its second-order generator. Under the static exchange-free connected matching (C16), this proves λ₁≥|λ₂|/2. Two explicit normalized spectral tests separate the two faces and give a sufficient condition for nonzero λ₂.

This derives a microscopic positivity statement without assuming a sign on the auxiliary-field integrand. A compensated reciprocal-profile construction accesses the second sign while excluding the uniform Fourier mode.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Partial result. Requires the stated collinear static connected matching including exceptional pair sums. The exchange terms without particle-hole symmetry have not been eliminated.

## Sources

[Theory of Out-of-Time-Ordered Transport](https://arxiv.org/abs/2512.11198), Sec. IV D and Appendix C, especially (C7), (C8), (C13) and (C16).

# PC-11137 · A magnetization bound on PDW drift and a fixed-valley alternative

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11137) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For parabolic opposite-patch selection Q(T)/Q(cold) cannot exceed M(T)/M(cold), even for large splitting while both contours survive. A competing valley stiffness bounds how much of the cold wavevector can come from exchange. A matched-valley coexistence model yields a constant peak with vanishing amplitude.

Computes the temperature trace for two specified mechanisms and supplies a simultaneous-error test, including passive band transfer, an onset constraint and a quantitative bound for mixed selection.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Model-level solution to the mechanism comparison. No assignment of valleys to measured bands or statistical rejection from unquoted uncertainties. The exact coincidence of two continuous onsets needs tuning in the example.

## Sources

[Zhao et al.](https://doi.org/10.1038/s41586-023-06103-7), [helical Rashba exchange proposal](https://arxiv.org/abs/2605.24362).

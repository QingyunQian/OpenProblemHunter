# PC-15102 · Surface-order memory and a matching fault exponent for universal unitary computation on fixed-dimensional grids

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15102) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

On an L^D cube with fixed D ≥ 2 I obtain memory budget order N/T + N/L, and a universal unitary compilation at N^(1−1/D−o(1)) per tick with polynomial space and depth overhead N^(1/D+o(1)). I give the corresponding positive-error moving-cut upper bound for arbitrary logical unitaries.

This transfers two virtual constructions to fixed dimensions using a fault-accounted routing schedule. The memory result allows a known terminal time and linear rate. Universal computation matches the long-duration exponent with a subpolynomial loss.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The lower transfers rely on the cited preprints and their respective adversary models. I verify the cut used here directly. No independent certification of the entire preprints is claimed. Constant factors and the optimal low-depth universal tradeoff remain open.

## Sources

[Breuckmann, Golowich and Vazirani, Thm. 7.1](https://arxiv.org/abs/2608.16857), [Zhang and Liu, Thm. 3 and the moving cut](https://arxiv.org/abs/2612.22638).

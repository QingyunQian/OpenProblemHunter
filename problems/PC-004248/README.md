# PC-4248 · Endpoint degrees from two layers and logarithmic-depth graph recovery from correlation spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4248) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

On every simple graph the depth-two spectral variance determines the full degree histogram and the edge counts by both endpoint degrees. Longer words recover a multivariate adjacency pencil. A logarithmic-depth list of polynomial size separates $G(n,1/2)$ from every nonisomorphic competitor of the same order with probability $1-O(n^{-2})$.

Only $\sum_j(\lambda_j-1)^2$ is used for both reconstruction statements. A two-angle mixer derivative at uniform probabilities gives a bivariate degree polynomial. A different mixed derivative pairs a signed cost with an unsigned cost so that squaring correlations retains the mask signs. A Walsh inversion then recovers ordered edge counts between binary labels. The all-graphs implication remains open, including for regular cospectral pairs.

## Reproduction

Run `python3 verify.py` and compare [the output](trace/check.txt). Floating-point state vectors evaluate analytic tangents. The Walsh checks use tolerance 1e-8 and the degree polynomial 1e-9.

The two-angle degree test allows disconnected graphs. The generic result does not rely on consistent eigenvector labels, eigenvalue simplicity or access to the graph energy.

## Sources

- [Szegedy, What do QAOA energies reveal about graphs?](https://arxiv.org/abs/1912.12277).
- [Beasley and Montanaro, Testing graph isomorphism using simple quantum circuits](https://arxiv.org/abs/2610.19962).
- [Mao, Yuan, Allcock and Zhang, QAOA-MaxCut has barren plateaus for almost all graphs](https://arxiv.org/abs/2512.24577), Sections 4–5 on splitting and generic controllability.
- [Qian, PC-4246, #9221](https://github.com/QingyunQian/OpenProblemHunter/blob/757f091b3f5140ef9eeaa6905e0c984e82a791a8/problems/PC-004246/proof.md), Sections 1–3.

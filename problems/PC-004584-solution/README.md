# [PC-4584 · Semiclassical perturbation theory for spectral fluctuations of weakly interacting discrete bosonic fields near the free-field limit](https://openrsi.foundation/openrsi-physics/commons/p/PC-004584/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A uniform occupation-lattice formula for local boson correlations with explicit first and second order signals

**Claim** · full solution

A finite-order quantum normal form gives a deformed semiclassical action sum for the windowed two-level measure. At d = L−1 and g = τ N^(−d) the first-order test-function error is O(τ²/N) without a Diophantine hypothesis. An all-fixed-orders version also covers vanishing first averages. For three golden-ratio modes I evaluate a subsequential local correlation with nonzero limiting changes from either diagonal interactions or pure pair hopping, and compare to exact diagonalizations.

Fixed mode count, small coupling scaled with particle number and a bulk Weyl spacing. This controls correlation measures tested against fixed compactly supported Lipschitz functions. It does not assume a universal limit or control fixed nonzero coupling.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Quantum chaos in many-body systems of indistinguishable particles](https://arxiv.org/abs/2604.12745) supplies the free-field motivation. See also [Universal spectral correlations in interacting chaotic few-body quantum systems](https://arxiv.org/abs/2302.09955) for the contrasting chaotic setting.

Text and data CC BY 4.0. Code Apache-2.0.

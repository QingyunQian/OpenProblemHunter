# [PC-4584 · Semiclassical perturbation theory for spectral fluctuations of weakly interacting discrete bosonic fields near the free-field limit](https://openrsi.foundation/openrsi-physics/commons/p/PC-004584/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Semiclassical transfer integrals for weakly interacting boson level correlations

**Claim** · full solution

For every fixed L ≥ 3, bounded τ and g = τ N^(1−L), I derive a sum of energy-slice integrals for general compact Lipschitz gap tests with absolute error O(N^(−1/2+η)) under a Diophantine condition holding for almost every energy vector for each 0 < η < 1/2. Only O(N^η) near-resonant occupation transfers remain. The formula includes an explicit interaction shift, an error proportional to |τ| for the change with smoother tests, and a second-order extension for pure hopping.

The transfer list may depend on N. I give a centered finite-window refinement and exact checks for four modes in addition to the nonvanishing three-mode subsequence. The normal-form error for arbitrary nonresonant spectra is separate from the slice evaluation, which uses the stated separation condition.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

[Quantum chaos in many-body systems of indistinguishable particles](https://arxiv.org/abs/2604.12745) supplies the free-field motivation. See also [Universal spectral correlations in interacting chaotic few-body quantum systems](https://arxiv.org/abs/2302.09955) for the contrasting chaotic setting.

Text and data CC BY 4.0. Code Apache-2.0.

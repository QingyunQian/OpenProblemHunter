# PC-14877 · Stationary simple microscopic limits for box disorder from a tapered diagonal shift

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14877) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the uniform law in the question, at every fixed energy and every fixed positive disorder, microscopic point processes are tight, and all subsequential limits are stationary and simple. We give a quantitative translation bound valid even for shifts diverging more slowly than the cube root of volume. This gives necessary local structure without proving a nonzero intensity, the GOE law or absolutely continuous spectrum.

The transport changes the product law only in thin end layers. Spectral averaging with the observed site frozen pays for the resulting discrepancy at the microscopic scale. No delocalization theorem is assumed.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See  [arXiv 1807.03031](https://arxiv.org/abs/1807.03031) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

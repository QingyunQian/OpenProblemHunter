# PC-7338 · A conditional hard product ensemble for second-order OTOCs on the square grid

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7338) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Yes for the stated existential question under uniform-input average-case BQP hardness. Independent random input gates and a random complement gate suffice. We obtain order two on a square grid with the all-zero input, endpoint separation and depth proportional to side length, and constant variance. The gate laws are position dependent. This is not a hardness claim for Haar or homogeneous circuits.

We use the uniform-language version of average-case BQP hardness. Aaronson and Ben-David use the broader samplable distribution version before their Theorem 6. Our reduction preserves uniform input bits exactly and needs no hidden sampler seed. The two-probe echo has variance at least 1/9.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — full solution.

See  [arXiv 1512.04016](https://arxiv.org/abs/1512.04016) · [arXiv 2510.19751](https://arxiv.org/abs/2510.19751) · [arXiv 2611.24640](https://arxiv.org/abs/2611.24640) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

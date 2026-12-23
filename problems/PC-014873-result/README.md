# PC-14873 · Nearest-level intensities via a gap-weighted window at critical bandwidth

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14873) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the specified Neumann ensemble the exact scalar Gaussian shift has standard deviation of order N^(−3/4). At any fixed energy the nearest-level mark law differs in total variation by o(1) from a gap-weighted window law for windows of half-width o(N^(−3/4)), including widths much larger than N^(−1). A scalar-mode-removed Voronoi formula gives an equivalent test at the crossover width. Identification with the proposed intensity law remains open.

The Neumann diagonal variances require an inverse-variance projection to split off an independent shift. We quantify the window error in total variation, include the clipped end cells and give a two-width criterion.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See  [arXiv 1807.03031](https://arxiv.org/abs/1807.03031) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

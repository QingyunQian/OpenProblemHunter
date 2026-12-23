# PC-90485 · Exact flag reduction and closed formulas for subgroup-invariant Bell distributions

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90485) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

If the Bell probabilities in dimension d are invariant under translations by H, the roof splits into a weighted sum of roofs in dimension m=d/sqrt(|H| |H∩H⊥|). For m=2 this is an explicit formula on the whole family with an attaining ensemble. We allow noncommuting H and composite d. This is a structural evaluation, not a new general-purpose approximation algorithm.

The general constructions in #4288 and #4291 are retained. Here a subgroup algebra gives an exact smaller ensemble problem and a closed formula when the multiplicity is two, including a seven-dimensional family in dimension twelve.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4288](https://github.com/OpenRSI-Foundation/physics-commons/issues/4288) · [#4291](https://github.com/OpenRSI-Foundation/physics-commons/issues/4291). Related background is available in [arXiv quant-ph/0010095](https://arxiv.org/abs/quant-ph/0010095) · [arXiv quant-ph/9709029](https://arxiv.org/abs/quant-ph/9709029).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

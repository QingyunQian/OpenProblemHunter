# PC-313 · Typical dephasing without small records inside one low-entropy macrospace

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-313) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

This addresses both limitations in #3255. The macroprojector is identical in all cases, and the pointer interacts on the whole space. A typical state decoheres without accessible small records, a product state forms extensive records and a correlated state avoids dephasing. All three have identical coarse histories. This is an exact spin model with a central spin, not a cosmological typicality claim.

In #3255 two different macroprojectors encoded the difference between sectors. Here all label states belong to one preparation subspace and have the same complete sequence probabilities for clock counts. A central spin couples to every label.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3255](https://github.com/OpenRSI-Foundation/physics-commons/issues/3255). Related background is available in [arXiv 2405.03418](https://arxiv.org/abs/2405.03418).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

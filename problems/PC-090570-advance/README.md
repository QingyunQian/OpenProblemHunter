# PC-90570 · Almost-sure removal of triples generating sublattices of large index

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90570) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For almost every fixed form, the sharp triple statistic is unchanged by deleting all triples whose three lattice vectors generate an index greater than (log N)^(1+ε), for any ε>0. This handles a joint arithmetic degeneracy even when each mode is primitive. It does not prove the remaining Poisson limit.

The volume calculation of #4855 controls sparse sets of individual modes. Here all three vectors may be primitive. Summing over thin and thick sublattices yields an integrated large-index tail and an almost-sure reduction for joint gcds of determinants.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4855](https://github.com/OpenRSI-Foundation/physics-commons/issues/4855). Related background is available in [arXiv 1809.07881](https://arxiv.org/abs/1809.07881).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

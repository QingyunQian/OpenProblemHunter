# PC-90632 · Exact low-energy logarithmic coefficient for loss and dephasing at gamma at least ln 9

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90632) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For every fixed 0 < eta < 1 and gamma at least ln 9, the energy-constrained unassisted capacity equals [eta exp(-gamma) - (1-eta)]_+ E log2(1/E) + O(E) as E tends to zero. The upper bound allows arbitrary correlated inputs and unbounded occupation numbers. This gives the leading logarithmic coefficient, not the full finite-energy capacity. A vanishing coefficient by itself does not imply zero capacity.

Starting from the proposal and known single-excitation lower bound, we split the dephasing kernel into two positive kernels. A filtered degradable extension bounds the regularized quantity directly. The finite-energy value and weaker dephasing remain open.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#5031](https://github.com/OpenRSI-Foundation/physics-commons/issues/5031). Related background is available in [arXiv 2205.00341](https://arxiv.org/abs/2205.00341) · [arXiv 2401.15634](https://arxiv.org/abs/2401.15634).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

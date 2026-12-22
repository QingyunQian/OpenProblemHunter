# PC-8890 · A shared quadratic risk term confines the low-dose advantage to loss branches

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8890) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

At small dose the best possible adaptive improvement over independent particles is at most (pi^2/3)(1-eta)D + O_eta(D^(3/2)), improving the coefficient 2 pi^2 in #4215. A matched quadratic term for the surviving branch cancels. The possible advantage on lost probes remains unresolved.

The previous comparison bounded both quadratic remainders separately. Near equality of the leading linear functional fixes the common no-loss quadratic form, improving the gap coefficient without assuming orthogonal adaptive histories.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4215](https://github.com/OpenRSI-Foundation/physics-commons/issues/4215). Related background is available in [arXiv 2203.10137](https://arxiv.org/abs/2203.10137).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

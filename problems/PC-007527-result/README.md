# PC-7527 · Modular variance and a square-root-boundary overlap criterion for the von Neumann area law

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7527) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For a unique gapped ground state the surprisal of a Schmidt value sampled with its probability has variance O(boundary) and explicit centered exponential moments on the inverse square-root boundary scale. Consequently the area law is equivalent to the existence of a rank exp(O(boundary)) approximation with squared overlap as small as exp(−O(√boundary)). We do not prove this overlap unconditionally.

In comparison with entanglement spread estimates, we center at the unsmoothed von Neumann entropy and derive an exponential moment bound directly from the gap, in a shrinking window of orders about one.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See  [arXiv 2004.15009](https://arxiv.org/abs/2004.15009) · [arXiv 2610.15199](https://arxiv.org/abs/2610.15199) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

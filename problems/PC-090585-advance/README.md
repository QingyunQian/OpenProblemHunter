# PC-90585 · A unique optimizer transition and small-p expansion for the one-mode reverse log-Sobolev constant

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90585) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For each inverse temperature there is a unique critical inverse exponent t_c>1. Within the sharp scalar formula of #4929 the endpoint wins below t_c, ties a single interior minimum at t_c and loses thereafter. The hotter optimum then decreases strictly toward equilibrium. We determine its leading displacement and the sharp constant to second order as p tends to zero. Quantum tensorization and finite-time observable optimization remain open.

The reduction in #4929 leaves a comparison at each parameter. We prove a global phase diagram by strict ratio ordering, including the jump, transversality and the leading small-p corrections.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4929](https://github.com/OpenRSI-Foundation/physics-commons/issues/4929). Related background is available in [arXiv 2311.09572](https://arxiv.org/abs/2311.09572).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

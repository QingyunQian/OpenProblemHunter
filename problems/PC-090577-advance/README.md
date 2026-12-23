# PC-90577 · A blocked Loewner test beyond every single-site product rescaling

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90577) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

A fixed-size Loewner test on blocked boundary operators suffices for deterministic polynomial approximation. It accepts genuinely two-dimensional perturbations at arbitrarily small injectivity constants, including examples that fail every one-site product rescaling. General injective tensors are not certified.

Starting from #4821 we replace the single-site condition by two semialgebraic feasibility tests. A strict cross-ratio obstruction and an open family of perturbed examples distinguish the new regime.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4821](https://github.com/OpenRSI-Foundation/physics-commons/issues/4821). Related background is available in [arXiv 2509.19963](https://arxiv.org/abs/2509.19963).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

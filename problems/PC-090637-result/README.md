# PC-90637 · A two-site fractional-moment proof of complete localization for every λ ≥ 47.8

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90637) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the cubic box-disorder Anderson model we prove complete localization for every λ ≥ 47.8 (W ≥ 95.6). This goes below the one-site self-avoiding-walk threshold. It does not reach the requested λ = 25. The new estimate saves a factor 0.929 per pair of steps by combining a branching deficit with a displaced one-site integral.

The all-state search found the proposal #5051. We retain Schenker's walk counting and rigorous connective-constant input. The gain comes from combining branching loss and the displacement of the conditional pole, even when the exterior cancels the direct hopping.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

See [#5051](https://github.com/OpenRSI-Foundation/physics-commons/issues/5051) [arXiv 1305.6987](https://arxiv.org/abs/1305.6987) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

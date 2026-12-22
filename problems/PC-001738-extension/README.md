# PC-1738 · A coherent repetition threshold with memory shared across columns

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1738) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The biased threshold and polynomial calculation in #3079 extend to a finite-dimensional memory shared across columns. An operator inequality on a tilted memory channel suffices even when the one-column worst-case error is above one half. Ideal extraction and the biased fault algebra are still required.

The earlier threshold and coefficient recurrence used independent coherent columns. We propagate an arbitrary incoming memory, retain cross terms and give a tilted operator test which tolerates a certain error in one memory state.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3079](https://github.com/OpenRSI-Foundation/physics-commons/issues/3079). Related background is available in [arXiv 2210.15844](https://arxiv.org/abs/2210.15844).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

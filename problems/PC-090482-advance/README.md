# PC-90482 · An adaptive T-count lower bound above 1.4237 per control from transverse masks

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90482) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For exact adaptive synthesis with arbitrary stabilizer workspace the liminf slope c* is at least the unique root c in (4/3,8/5) of c h₂(3−4/c)=1, approximately 1.4237102577. We give an integral finite-size obstruction as well. This improves the 4/3 bound in the problem, without deciding the optimum.

Qingyun Qian also proposed the problem. We build on the valuation argument credited to the reviewer in the problem and the stabilizer projection reduction of #4316. The improvement counts how many different logical expectations have to be expensive on one branch. This goes beyond the 4/3 slope and complements the small exact enumeration.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4316](https://github.com/OpenRSI-Foundation/physics-commons/issues/4316). Related background is available in [arXiv 1904.01124](https://arxiv.org/abs/1904.01124) · [arXiv 2610.31115](https://arxiv.org/abs/2610.31115).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

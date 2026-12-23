# PC-90469 · Ten exchange pulses are necessary for the exact six-spin DFS CNOT

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90469) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The exact gauge-independent leakage-free CNOT needs at least ten nearest-neighbor exchange pulses. If bond 1 is absent and there are at most three bridge pulses then at least three pulses are needed on bond 4. This excludes the last nine-pulse count vector of #4323. The optimum up to the known construction remains open.

Qingyun Qian also proposed this problem. We use the count restrictions of #4323. The new ingredient is an induced five-spin sector and a triangular rank obstruction ruling out its last possible nine-pulse vector.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4323](https://github.com/OpenRSI-Foundation/physics-commons/issues/4323). Related background is available in [arXiv 1102.2909](https://arxiv.org/abs/1102.2909).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

# PC-90549 · Full-mode local control of the step oscillator for times above 3π/2

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90549) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For every T>3π/2 the answer is affirmative, including phase. In fact the endpoint covers a physical unit-sphere neighborhood in the larger space X=D(H^{3/4}). The control cost is O(sqrt(distance in X)). This upgrades the projected reachability of #4838. We leave π<T≤3π/2 open.

The linear interpolation in #4838 lost weak modes. Here a pair of opposite pulses gives a second-order right inverse on the full weak set. The space is larger than the one in the question.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4838](https://github.com/OpenRSI-Foundation/physics-commons/issues/4838). Related background is available in [arXiv 2504.16641](https://arxiv.org/abs/2504.16641).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

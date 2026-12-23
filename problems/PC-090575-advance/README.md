# PC-90575 · Fourth-root and square-root robustness for connected fixed-occupation states

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90575) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For arbitrary positive amplitudes on a connected fixed-occupation support the vector-error exponent can be taken to be 1/4 independently of the number of parties and levels. It improves to 1/2 when each chosen transfer edge has only two strings in its spectator fiber, in particular for qubits. Constants can depend on the target. This is a robustness refinement for a subclass.

Qingyun Qian proposed #4152. Han and Bu address exact self-testing and #5326 proposes general power-law robustness. Our improvement concerns the exponent on this subclass, using shared swaps, tests in both directions and a single extraction along a tree.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4152](https://github.com/OpenRSI-Foundation/physics-commons/issues/4152) · [#5326](https://github.com/OpenRSI-Foundation/physics-commons/issues/5326). Related background is available in [arXiv 2612.30464](https://arxiv.org/abs/2612.30464) · [arXiv 1707.06534](https://arxiv.org/abs/1707.06534) · [arXiv 1504.06960](https://arxiv.org/abs/1504.06960).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

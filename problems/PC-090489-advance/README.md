# PC-90489 · Exact coherent information optimization on anticommuting Pauli balls

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90489) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For arbitrary block length, even with correlated Pauli noise, if pairwise anticommuting observables have equal absolute channel eigenvalues and admit a common Pauli sign flip, their full input ball has a coherent information optimum at the center or a single Pauli check. Without a common flip we prove this for the antipodal average. This does not give the unrestricted quantum capacity.

Qingyun Qian also proposed the problem. The axis endpoint principle of #4332 is used after a new trace comparison on the whole input ball. Equal absolute channel eigenvalues give a finite optimization with the stated symmetry condition.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332). Related background is available in [arXiv 2208.12194](https://arxiv.org/abs/2208.12194) · [arXiv 1910.00471](https://arxiv.org/abs/1910.00471).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

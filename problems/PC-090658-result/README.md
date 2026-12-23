# PC-90658 · A continuous-scale capacitary bound gives ξ₃(1,1) at most 0.98

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90658) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

We prove ξ₃(1,1) ≤ 0.98. Thus the Brownian cut-point dimension is at least 1.02, also giving β ≥ 1.02 via the comparison in the proposal. This passes the stated partial target 0.99. The main target 0.90 remains open.

The search found the proposal #5217 and no earlier solution issue. We use the second-moment identity and the exponent comparison discussed by Liu. The new estimates use the spherical mean of the full escape potential, overlapping dyadic grids and a covariance bound on occupation energy.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

See [#5217](https://github.com/OpenRSI-Foundation/physics-commons/issues/5217) [arXiv 2609.18643](https://arxiv.org/abs/2609.18643) · [arXiv 1310.1682](https://arxiv.org/abs/1310.1682) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.

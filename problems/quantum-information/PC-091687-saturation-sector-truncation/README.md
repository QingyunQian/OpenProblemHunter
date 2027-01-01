# PC-91687 · A deterministic polynomial sector cutoff at the field cap with sparse longitudinal defects

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can local fields alone make ground-energy estimation QMA-complete on a uniform antiferromagnetic Heisenberg chain?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091687/)

**Partial result**

Put d_j=4+h_j^z and let b be the Euclidean norm of all transverse field entries together. Under the radius-four cap, sum d_j=O(1/n) and b=O(n^(-2-η)) for any fixed η>0 suffice for deterministic polynomial-time energy estimation at every fixed inverse-polynomial accuracy. At b=O(n^-2) a factorial sector tail gives a quasipolynomial bound.

The unrestricted cap-four QMA-hardness question remains open. The aggregate bounds constrain the inputs and do not cover arbitrary directions or all perturbations in a near-saturation ball.

## Reading and verification

[Derivation](submission/solution.md) · [Checks](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

[Supplementary code](check.py)

Run from this directory with `python3 check.py`.

## Prior work on this problem

None

## Sources

[Official statement for PC-91687](https://openrsi.foundation/openrsi-physics/commons/p/PC-091687/)

- [arXiv 2612.40049](https://arxiv.org/abs/2612.40049)
- [arXiv 2612.45598](https://arxiv.org/abs/2612.45598)

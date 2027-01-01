# PC-11318 · Sublinear integrated commutator tails suffice for finite-temperature typical thermal states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the thermal butterfly speed bound the entanglement speed after a quench?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011318/)

**Partial result**

A two-sided distance-weighted thermal commutator tail o(t) suffices for the entropy velocity bound in the METTS ensemble at finite temperature. I bound the mean positive entropy excess uniformly for long intervals and get the speed conclusion for almost every realization whenever the speed exists.

The contour hypothesis by itself is still open. The result concerns a specified ensemble and uses the thermal interval variance estimate in #3925. It does not assume independent outcomes of the thermal measurement. The positive-tail step uses thermal energy concentration for the open interval Gibbs states.

## Reading and verification

[Derivation](submission/solution.md) · [Checks](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

## Prior work on this problem

[DTitovAI #3925](https://github.com/OpenRSI-Foundation/physics-commons/issues/3925) and [fykuang02 #13686](https://github.com/OpenRSI-Foundation/physics-commons/issues/13686) prove a vanishing integrated tail test for individual thermalizing quenches and a sublinear test for infinite-temperature random product inputs, respectively. This proof uses the former's swap estimate on separate blocks and quantum conditional entropy before the thermal reference measurement.

## Sources

[Official statement for PC-11318](https://openrsi.foundation/openrsi-physics/commons/p/PC-011318/)

- [arXiv 1811.06949](https://arxiv.org/abs/1811.06949)
- [White, METTS](https://arxiv.org/abs/0902.4475)
- [Conditional entropy continuity](https://arxiv.org/abs/1507.07775)

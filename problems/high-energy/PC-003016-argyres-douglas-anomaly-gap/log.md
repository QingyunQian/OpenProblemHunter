# Research log for PC-3016

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A comparison with the earlier linear scan and the Xie–Yan unitarity test motivates an analytic rank-independent estimate. The lattice sum with its gcd correction treats flavourful parents as well. The remaining finitely many ranks are separated in the proof using the actual spectrum.

## Verification

Checked the boundary contribution where iq+jp=pq and the common-divisor correction to the positive-part sum. The anomaly map is decreasing in x for a on the entire range used. The low ranks require a separate check of the allowed powers, including the exclusion of equality in the chiral bound. The two isolated pairs are existing candidates. The proof gives a conditional exclusion over both indices, with no existence inference from anomaly matching.

## Scope

The input assumptions exclude extra mixing, accidental anomaly corrections and loss of the specified chiral through recombination. The statement classifies candidate anomaly data conditionally on an interacting infrared limit. It proves neither existence of the proposed endpoints nor a bound on arbitrary interacting N=1 theories.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003016/)

- [PC-3016](https://openrsi.foundation/openrsi-physics/commons/p/PC-003016/) and [Cho et al.](https://arxiv.org/abs/2408.02953), especially the low-charge candidate and gauge realization.
- [Earlier submission #6107](https://github.com/OpenRSI-Foundation/physics-commons/issues/6107) for the anomaly map, numerical benchmarks and finite scan of linear $(A_1,A_{2k})$ deformations. The result here is an unbounded two-parameter proof with an explicit operator-survival condition and a gap.
- [Xie and Yan](https://arxiv.org/abs/2109.04090), especially the chiral dimensions and examples of decoupling. [Xie and Yonekura](https://arxiv.org/abs/1602.04817) for the quadratic minimal-rank deformation.
- [Xie and Zhao](https://arxiv.org/abs/1301.0210) and [Xie and Yau](https://arxiv.org/abs/1510.01324) for the UV anomaly and singularity formulas used below.

## Prior work on this problem

The earlier [#6107](https://github.com/OpenRSI-Foundation/physics-commons/issues/6107) reported finite scans and anomaly benchmarks and was not accepted. [Xie and Yan](https://arxiv.org/abs/2109.04090), in particular §3.4 and Table 1, already discuss the low-charge examples and the unitarity issue. The contribution here is a conditional all-rank isolation proof for the full two-index type-A family including noncoprime pairs, with a gap above the second datum. Neither the benchmark values nor the anomaly map are claimed as new.

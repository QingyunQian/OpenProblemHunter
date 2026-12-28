# PC-10683 · A two-collar flux threshold and a low-temperature bound for the four-dimensional clock Gibbs state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10683) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** For fixed q ≥ 2, p_L tends to one if β[1−cos(2π/q)] > log(64(q−1)) in the stated normalization. Thus the asymptotic trace distance from short-range preparations is at least (q−1)/(2q) in this nonzero-temperature range. More generally the finite-size lower bound is [p_L − (q+1)/(2q)]₊.

The contribution is a two-view optimization with separate offsets, a quantitative Weyl-pair threshold for arbitrary q and an elementary low-temperature estimate with the global coboundary condition. The intermediate window remains open.

[König and Pastawski, Sec. IV](https://arxiv.org/pdf/1310.1037) use uncertainty, separated logical representatives and disjoint causal cones. [De Roeck, Lucas and Vandenbosch, Remark on ground-state preparation with shared randomness](https://arxiv.org/pdf/2612.17064) apply the obstruction to periodic toric codes. Those principles underlie the preparation argument here. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10017#issuecomment-8116987130).

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Question and dynamical motivation](https://arxiv.org/abs/1603.07805), [qubit low-temperature results](https://arxiv.org/abs/2612.17064), [thermal gauge codes](https://arxiv.org/abs/2605.09122).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10017#issuecomment-8116987130) · [Revised argument](proof.md)

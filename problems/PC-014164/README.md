# PC-14164 · A sharp joint limit of damping and dephasing capacity via a variance bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14164) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Writing x = (1−2p)² and D = 1−h₂(p), I obtain 0 ≤ D−Q₂ ≤ Cg[1+log²(x/g)] for 0 < g ≤ x. Thus Q₂ is asymptotic to x/(2 ln 2) as x tends to zero along every g = o(x). A fixed-damping bound also improves the leading two-rail coefficient.

The relative gap closes at a mixed-noise corner, including paths for which a g log(1/g) loss would dominate the target capacity. The key estimate bounds excitation-count pinching at variance mx/4 and sums over accepted dyadic sizes.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Partial result. Bisection and weight projection are prior techniques. The general fixed-interior capacity remains open.

## Sources

[Pirandola on the channel and converse](https://arxiv.org/abs/2612.01368), [two-rail reference](https://arxiv.org/abs/2405.06231), [Czechlewski et al. on bisection](https://arxiv.org/abs/0811.4046) and [permutation-invariant distillation](https://arxiv.org/abs/1109.3904).

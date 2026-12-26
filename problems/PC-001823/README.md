# PC-1823 · Sharp natural-arrival controls for a return-probability Markov witness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1823) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A randomized natural-arrival arm and an explicit 16-variable linear program give the tight bound on the untouched return probability from the stated marginal and disturbance controls. A hidden-history construction proves why fresh preparations alone cannot certify the needed transfer.

This separates clock drift, arrival memory, false tagging and induced returns without assuming that only two visible macrostates exist. I give a finite-data decision rule, a saturating example and an impossibility statement for unconstrained hidden disturbance.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

An operational answer, with no claim of experimental data. Uniform coverage of the disturbance bound is an explicit physical assumption. A test using the direct joint bound tests noninvasiveness as well as macrorealism.

## Sources

[Original review](https://arxiv.org/abs/1304.5133), [experimental checks](https://arxiv.org/abs/1209.2176), [follow-up on macrorealism](https://arxiv.org/abs/2212.11616).

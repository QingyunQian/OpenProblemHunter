# PC-15792 · Certified distinct optimal stacks in a binary harmonic superlattice

**Partial result.** The optima are specific to period eight. The springs are chosen by k² = w/c to realize prescribed leading transport weights. Amorphous materials, Slack and Cahill comparisons, unrestricted periods and aperiodic order are outside the result. For longer equimolar rings of N planes with h unlike interfaces the leading in-plane value is 1/2 + h/(4N). The two-block stack A⁸B⁸ gives 17/32, already below the period-eight optimum, and grouped stacks approach 1/2 at leading order.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015792/) · Period-eight model

In a specified self-consistent-reservoir crystal with four layers of each of two pinned materials per eight-plane period, alternating planes minimize cross-plane conductivity and grouped planes minimize in-plane conductivity. Exact resolvent formulas give the two minima, within 0.001 of 1/4 and 9/16 in the stated scaled units. Both beat the corresponding equimolar substitutional alloy with the same force constants.

Model materials, a classical pinned branch and a specified weak intercell coupling. These are absolute optima in the stated structural class. No empirical floor for a specific chemical pair or free-standing acoustic crystal is inferred.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Bonetto, Lebowitz and Lukkarinen](https://arxiv.org/abs/math-ph/0307035) for the reservoir framework. [Simkin and Mahan](https://arxiv.org/abs/cond-mat/9907368) and [Mizuno et al.](https://www.nature.com/articles/srep14116) for superlattice comparisons.

Text and data CC BY 4.0. Code Apache-2.0.

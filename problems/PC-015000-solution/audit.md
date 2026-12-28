# Checks and dependencies

* The principal new step is the [local boundary lemma](boundary.md). In its use $`v`$ is the **negative** of the log-distance defect. Its Laplacian is positive by the submean inequality at zeros, and bounded above by the activity measure by positivity of the limiting divisor current. Neither inequality alone would suffice.
* The only almost-everywhere orbit input is Theorem 1.2 of Bianchi and He (preprint v1). Use $`k=m=1`$ in its notation and shift past persistent critical hits. Its rank statement, convergence of Lyapunov averages and convergence for continuous test functions are all used. A parameter derivative lower bound alone need not give the fixed parameter disk in Section 1.
* For the centered-ball differentiation step there is no doubling hypothesis. The total variation error on a rescaled disk is bounded by the differentiated mean absolute error times the bounded rescaled mass of that disk.
* The zoom uses $`d^N`$ times the pulled-back activity measure and $`d^N`$ times the pulled-back defect. Both occur after taking the limit defining the defect. The indices $`N`$ of the zoom have no required relation to the subsequence indexing the divisors.
* A parabolic multiplier that occurs only at isolated parameters can be discarded at the density-point step. For persistent parabolics we use an attracting half-plane in a coordinate with persistent local order. No assertion of continuity of all Julia sets is needed.
* For rotation components the convergence of return iterates holds in the interior only. The integrals against differentiated test functions near the boundary are controlled by the fixed mapping degree on that component and the smallness of the continuous zero extension. No assumption on boundary length or accessibility enters. The pushforward contradiction uses localized cutoffs, and works for preimages of both Siegel disks and Herman rings.
* For a generic exceptional point the use of polynomial coordinates changes the comparison potential. The original spherical log distance on an escaping component could have a nonzero normalized limit if $`m`$ is near $`n`$. The polynomial calculation uses the affine difference and keeps the correct activity normalization.
* All multiplicities here come from the full return equation. Neither a restriction to exact period nor Möbius inversion occurs. In the last step, summable errors are chosen before applying Fubini. We do not infer convergence of positive currents just from convergence on individual slices.
* As a sanity check, if there is no active parameter, the proof terminates at the passive-divisor assertion. There need not be convergence of the particular choice of log potentials to zero on every passive family.

## Independent proof and exact portrait checks

* The inverse graph is rotated inside a fixed open set preserving the face assignments. The area estimate for vertices is tested against smooth densities. No point-target equidistribution in parameter space is assumed in that estimate. Formula (3) charges a missing sheet at most twice when passing from all islands to univalent ones.
* The small domains and last block length $`k`$ are fixed before taking the final time to infinity. There is no need for a uniform continuity estimate on branches of inverse iterates as $`k`$ grows. All bounds involving the spherical area of a chosen interior disk may depend on that fixed choice.
* In (9) the energy of $`F_m`$ costs $`O(d^m)`$ against a potential of size $`O(d^{-m-p+k})`$. This works even for logarithmic or slower growth of $`p`$. The limiting fiber measure has no atoms, including at the critical values of the fixed block.
* The coefficient $`1-1/d`$ uses two growing times. It would be false in general with the earlier time fixed. For $`z^d+t`$ at time one the generic local degree of the preceding entry is $`d`$. For fixed period, the finite set in (1) is counted with the order of the single-variable equation. The infinity root in polynomial coordinates contributes nothing.
* A transverse slice at a smooth generic point preserves the equation order. Shorter periods are first bounded in reduced counts. Only after proving tightness of weights or near-total simplicity do we discard such points with their original weights.
* The integer polynomial checks use monic factors. Any common characteristic-zero factor of a retained polynomial and an excluded equation, or its own derivative, would leave a positive-degree monic factor modulo the specified prime by Gauss' lemma. The complete integer divisions also verify that no admissible factor was lost.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

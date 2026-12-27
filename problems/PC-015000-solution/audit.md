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

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

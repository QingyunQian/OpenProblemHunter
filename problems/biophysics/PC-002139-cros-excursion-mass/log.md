# Research log for PC-2139

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the population observable in the original model with the seed-avalanche scaling assumptions. The submedian result uses deterministic counting of quiet windows and a stationary allocation of area to starts. For the median I checked the graph sampling hypothesis separately and used fresh firing draws to control atoms.

## Verification

The firing argument uses recovery after silence, without assuming an instantaneous noise floor after reset. I checked the two lower bounds for the excess area, cancellation of the start rate and the DP mean powers against the two-dimensional spreading data. At the median, equality atoms require a separate O(1/L) bound. The small-excursion estimate divides by the start rate, not the occupied fraction. The two strict exponent gaps are different.

## Scope

The answer concerns simultaneous DP scaling of the specified population observable with fixed nonzero drive per excitatory site and fixed time bin. It does not infer separate non-DP exponents, exclude a fit on a restricted range, or classify the underlying synchronization transition. The endpoint proof specifies a local dilution assumption. Above-median multipliers, vanishing drive, or size units changing with lattice size are distinguished below.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002139/)

- [CROS update, avalanche definitions and threshold comparisons, Eqs. (1)–(4) and Fig. S2](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1006924)
- [Theoretical foundations of studying criticality in the brain](https://arxiv.org/abs/2306.05635)
- [Avalanche and spreading exponents in systems with absorbing states](https://arxiv.org/abs/cond-mat/9811287)
- [High-precision Monte Carlo study of directed percolation, two spatial dimensions](https://arxiv.org/pdf/1201.3006#page=8)

## Prior work on this problem

The CROS study varied the threshold and compared finite-size exponents and shapes. The review leaves the large-lattice question open. I use a stationary area identity and a separate estimate of the rate of small excursions to test the joint scaling limit. The reference DP powers are standard. I found no earlier Commons submission for this problem.

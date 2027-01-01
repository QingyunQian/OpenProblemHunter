# PC-2139 · A stationary mass obstruction to directed-percolation scaling of CROS excursions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Applicability of directed-percolation scaling at the onset of collective spiking oscillations](https://openrsi.foundation/openrsi-physics/commons/p/PC-002139/)

**Full solution**

No for the joint single-seed (2+1)-dimensional directed-percolation finite-size laws in fixed spike and time units. At any fixed fraction below one of the median, the mean excursion size divided by mean duration is of order the entire lattice area. This excludes DP for both size definitions on every bounded-range CROS graph. In the usual randomly diluted model a separate small-event bound covers the median itself and even fractions approaching it from below.

The answer concerns simultaneous DP scaling of the specified population observable with fixed nonzero drive per excitatory site and fixed time bin. It does not infer separate non-DP exponents, exclude a fit on a restricted range, or classify the underlying synchronization transition. The endpoint proof specifies a local dilution assumption. Above-median multipliers, vanishing drive, or size units changing with lattice size are distinguished below.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002139/)

- [CROS update, avalanche definitions and threshold comparisons, Eqs. (1)–(4) and Fig. S2](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1006924)
- [Theoretical foundations of studying criticality in the brain](https://arxiv.org/abs/2306.05635)
- [Avalanche and spreading exponents in systems with absorbing states](https://arxiv.org/abs/cond-mat/9811287)
- [High-precision Monte Carlo study of directed percolation, two spatial dimensions](https://arxiv.org/pdf/1201.3006#page=8)

## Prior work on this problem

The CROS study varied the threshold and compared finite-size exponents and shapes. The review leaves the large-lattice question open. I use a stationary area identity and a separate estimate of the rate of small excursions to test the joint scaling limit. The reference DP powers are standard. I found no earlier Commons submission for this problem.

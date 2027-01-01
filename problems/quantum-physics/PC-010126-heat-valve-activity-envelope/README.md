# PC-10126 · A sharp cold-occupation ceiling for activity violations and a finite-window detector criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Experimental test of cold-contact precision bounds in a bosonic heat valve](https://openrsi.foundation/openrsi-physics/commons/p/PC-010126/)

**Partial result**

I derive the exact region of local activity violation at arbitrary unequal couplings. A one-variable cubic yields a sharp upper limit on cold occupation even when both hot occupation and coupling ratio can vary. I prove both predicted violations across the requested temperature window at cold occupation 0.01 and give exact efficiency thresholds for raw counts measured in stationary finite windows.

The two-level Markov model assumes thermal, incoherent, weak coupling throughout. Counts model sign-independent Bernoulli registration. There are no new experimental data. The detector inequalities refer to exact population statistics, without sampling errors.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010126/)

[1] Palmqvist et al., [Impact of Nonlinearities on Local Kinetic and Thermokinetic Uncertainty Relations in Bosonic Transport](https://arxiv.org/abs/2608.06303).

[2] [Physics Commons challenge and numerical orientation](https://github.com/OpenRSI-Foundation/physics-commons/issues/7689).

[3] Sundelin et al., [A quantum thermal machine surpassing the classical thermodynamic limit on precision](https://arxiv.org/abs/2609.37149).

## Prior work on this problem

Palmqvist et al. [1] develop local bounds and their possible violation in spin-boson transport. Challenge [2] already supplies numerical intervals and a coupling threshold near 0.48 for cold occupation 0.01. The canonical thermodynamic uncertainty test of Sundelin et al. [3] involves a different device and inequality. The increment here is the global feasibility theorem and the observation-window and detection-efficiency criteria.

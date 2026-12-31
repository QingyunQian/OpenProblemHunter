# PC-7408 · Finite-volume mixing and a length-uniform spread of resolved peak spacings under conserved white currents

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can conserved noise select a wavelength of nonreciprocal Cahn–Hilliard waves?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007408/)

**Partial result**

At fixed noise strengths any two initial wave trains with the same means converge in total variation to the same law at each finite period. As the period grows the pooled resolved spacings are uniformly integrable. With arbitrarily high probability every prescribed finite set of admissible gaps occurs with positive densities bounded below independently of the period. This rules out concentration at a single spacing, including after fixed prominence filtering.

The problem does not specify noise covariance or a peak detector. I chose independent additive white currents and a fixed smooth sampling rule, and take long time before large volume. Positive lower probabilities can be small. This does not identify a universal limiting wavelength or address vanishing noise.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007408/)

[Brauns and Marchetti](https://arxiv.org/abs/2306.08868), model and discussion of wavelength selection. [Chen #8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392) reports numerical evidence for loss of initial dependence and finite peak-count spacing. The present argument addresses the continuum stochastic dynamics for a specified detector. [Kulik and Scheutzow, A coupling approach to Doob's theorem](https://page.math.tu-berlin.de/~scheutzow/RLM-2015-026-001-07.pdf) for convergence from equivalence of transitions. [Debussche and Zambotti](https://arxiv.org/abs/math/0601313) for background on the different scalar reflected conservative equation.

## Prior work on this problem

[Yixiong Chen #8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392) reports finite-time simulation results. The present continuum argument proves mixing and controls rare gaps and the frequency of different spacings as length tends to infinity.

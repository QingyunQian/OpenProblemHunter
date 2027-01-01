# PC-15028 · A coherent eccentric and precessing tidal waveform with mode torque and radiative interference

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Dynamical neutron-star tides with orbital eccentricity and spin precession](https://openrsi.foundation/openrsi-physics/commons/p/PC-015028/)

**Full solution**

I compute the leading dynamical tidal perturbation of the waveform by quadratures for equal-mass effective neutron stars with one tilted spin and two quadrupolar multiplets each. In a common precessing frame the mode response separates into five chirped amplitudes. Both the second and eccentric third harmonic cross the lower primary multiplet in the specified interval. At 60 degrees the five squared projection weights are 81, 108, 54, 12 and 1 divided by 256. The strain includes direct mode radiation and the changes to the entire orbit and spin motion.

A leading weak-tide post-Newtonian prediction with specified effective stellar parameters, secular point dynamics and damping. No claim is made about nonlinear locking, detector significance or merger precision. The finite-time waveform integrals retain overlapping components. The simpler stationary-phase energy estimate only applies to isolated crossings.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015028/)

- [PC-015028, official expert prompt and earlier results](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json).
- [Dynamical tides in GR](https://arxiv.org/abs/1608.01907) and [spin effects on dynamical tides](https://arxiv.org/abs/2103.06100) for the response-action approach.
- [Eccentric g-mode resonances](https://arxiv.org/abs/2602.15111), [precessing eccentric PN waveforms](https://arxiv.org/abs/2604.11903) and [aligned orbital simulations](https://arxiv.org/abs/2611.31172) for comparison.

## Prior work on this problem

No matching solution was found in the all-state issue search. Earlier work treats eccentric mode passages, precessing waveforms with adiabatic matter terms, and rotating dynamical tides. The calculation here combines those effects in one explicit weak-tide model with a finite-time mode response and orbital first variation.

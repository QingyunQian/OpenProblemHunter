# Research log for PC-15028

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The orbital harmonics and the tilt can be kept simultaneously by evolving a common rotating frame. With equal masses and a single nonzero background spin the generator left over in this frame has a fixed axis. One convolution per component supplies the input to a linear orbital variation and a coherent strain calculation.

## Verification

I checked the action derivatives of the secular Hamiltonian at fixed G and fixed Λ and the subtraction of the frame rotation in the pericentre and mode frequencies. The k = 2 weight column sums to one. Expanding the Newtonian anomaly gives coefficients 7e/2 and −e/2. The finite-time mode integral preserves phases, and the strain varies both the orbital and material quadrupoles. The internal heat model does not count gravitational radiation as internal damping.

## Scope

A leading weak-tide post-Newtonian prediction with specified effective stellar parameters, secular point dynamics and damping. No claim is made about nonlinear locking, detector significance or merger precision. The finite-time waveform integrals retain overlapping components. The simpler stationary-phase energy estimate only applies to isolated crossings.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015028/)

- [PC-015028, official expert prompt and earlier results](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json).
- [Dynamical tides in GR](https://arxiv.org/abs/1608.01907) and [spin effects on dynamical tides](https://arxiv.org/abs/2103.06100) for the response-action approach.
- [Eccentric g-mode resonances](https://arxiv.org/abs/2602.15111), [precessing eccentric PN waveforms](https://arxiv.org/abs/2604.11903) and [aligned orbital simulations](https://arxiv.org/abs/2611.31172) for comparison.

## Prior work on this problem

No matching solution was found in the all-state issue search. Earlier work treats eccentric mode passages, precessing waveforms with adiabatic matter terms, and rotating dynamical tides. The calculation here combines those effects in one explicit weak-tide model with a finite-time mode response and orbital first variation.

## Revision · 2027-01-01 07:00:24 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17293#issuecomment-8271556839)

Replaced zero data with a forced start. Integrated the conservative Taylor coefficients for order reduction and the full tidal variation. A precession check exposed a missing power of n in the first test implementation. Corrected K and reran both resolutions, then independently isolated N = 2 and 3. Compared against the point inspiral time and checked waveform differences.

Whole problem in the specified first-variation, secular post-Newtonian model. The reported phase and strain changes are coefficients of the tidal strength, evaluated at equal time.

# Computation log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The two programs have the same arguments. They are ambient radius in micrometres, frequency in kHz, exponent, maximum angular degree, time step fraction, number of radial and coupled settling periods, pressure interval and increment in atmospheres, harmonic coefficient, noise amplitude and a flag disabling positive acceleration in the shape equation.

The pressure profiles in soft.txt and hard.txt denote the smaller and larger harmonic coefficients. cut.txt deletes the destabilizing acceleration term. fine and modes tables refine temporal and angular resolution. The pos and other suffixes cover the earlier and later trapping transitions. shape and ten cover the smaller coefficient's 5% and 10% intervals.

The columns include orbit closure (maximum change of radius and wall speed in units of ambient radius and its product with angular frequency), extreme radii, peak Mach number, cosine moments, sine moment, maximum Floquet modulus, peak thermal and per-unit coherent responses, thermal peak phase, strongest individual thermal response, degree and quadrupole, trapping margin, combined response, phase, maximum through the first rebound, on the first rebound and a pre-reversal diagnostic, minimum-radius phase and radius at the response peak. Phase is elapsed cycle fraction. The pre-reversal diagnostic samples inward motion with negative acceleration while the radius sets new minima. The second integrator uses a triangular square root. The separate larger-radius stress test is outside the claimed pressure diagram.

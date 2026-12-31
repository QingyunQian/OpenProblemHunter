# PC-11200 · Different second-order exponents with the same four-fifths law under smooth single-shell forcing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Forcing universality of longitudinal velocity intermittency in isotropic turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-011200/)

**Full solution**

For the stated statistical and scale conditions, the answer is no already at $p=2$. I construct stationary homogeneous isotropic Navier–Stokes laws with $\zeta_2=1/2$ and $2/3$, both with the same positive limiting mean dissipation, an expanding forward-flux interval, bounded rms velocity and the four-fifths law. Each forcing rule is independent of viscosity. Only the distribution of the frequency of one smooth large-scale forcing component changes.

The construction allows feedback at the forcing scale and nonergodic ensembles. The applied force is smooth and has finite moments at each viscosity, but its second moment is not uniformly bounded. Rare members carry the flux. This refutes universality from the stated assumptions alone and makes no prediction for a selected chaotic attractor, a uniformly bounded force covariance or Gaussian white stirring.

## Reproduction

See [the proof](submission/solution.md), including convergence of the logarithmic derivative. Run Python 3 on verify.py in submission/ for a check of the Fourier recurrence, the frequency kernel and the long-tail slope calculation.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011200/)

S. Khurshid, D. Donzis and K. R. Sreenivasan, [Emergence of universal scaling in isotropic turbulence](https://arxiv.org/abs/2211.06307), for numerical context on different forcing mechanisms. The resonant shear equation used in §2 also occurs in [PC-8616, §3](https://github.com/QingyunQian/OpenProblemHunter/blob/7292c2e9e1be9dd30f87aebbccc503889f160fde/problems/fluid-dynamics/PC-008616-pressure-flux-counterexample/submission/solution.md). The viscosity-independent forcing rules, off-resonant frequency mixture and adjustable exponents here are separate constructions. The argument below includes a derivation of the forced third-order identity.

# PC-13649 · Weak forced inertial waves on a fixed leading jet and the first stress-driven mean correction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Controlled quasilinear limit for rotating turbulence with a condensate](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

**Partial result**

On a fixed interval of jet turnover times I compare the full and quasilinear systems for a weak packet on a jet fixed at leading order with Coriolis frequency $N^{1/3}$, forcing wavelength of order $1/N$, wave amplitude $\delta=N^{-6}$ and viscosity $\delta^2/24$. Both systems agree to $o(\delta)$ in wave velocity and $o(\delta^2)$ in the mean at jet scales. The limiting wave work on the jet, in units of $\delta^2$, starts at $1/24$, twice the viscous loss. The shear enters the leading wave energy equation with the opposite transfer. The rescaled change in the mean does not enter the limiting wave equation.

I withdraw the full-solution claim. This construction does not give a two-way limiting system in which an evolving mean changes the leading wave dynamics. The forcing is prescribed and the initial packet is well prepared.

## Reproduction

Read [the proof](submission/solution.md) for the estimates. Run Python 3 on verify.py from submission/ to compare the exact amplitude equations and the averaged stresses and check the limiting work against viscosity.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

S. Gomé and A. Frishman, [Waves maintain large-scale 2D flows in rotating turbulence and cause their demise](https://arxiv.org/abs/2509.18323), for the wave-to-condensate mechanism and the quasilinear setting. Here a deterministic packet permits explicit error bounds and a calculation of the limiting work.

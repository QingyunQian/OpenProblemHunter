# PC-13649 · A finite-time quasilinear limit with positive leading wave work on a rotating jet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Controlled quasilinear limit for rotating turbulence with a condensate](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

**Full solution**

On a fixed interval of jet turnover times I obtain a controlled quasilinear limit with Coriolis frequency $N^{1/3}$, forcing wavelength of order $1/N$, wave amplitude $\delta=N^{-6}$ and viscosity $\delta^2/24$. Both systems agree to $o(\delta)$ in wave velocity and $o(\delta^2)$ in the mean at jet scales. The limiting wave work on the jet, in units of $\delta^2$, starts at $1/24$, twice the viscous loss. The shear enters the leading wave energy equation with the opposite transfer.

This is an existence result for well-prepared waves and prescribed time-dependent forcing. The mean equation is resolved on the scale of its first change, over order-one times containing increasingly many inertial periods. It does not give order-one jet evolution on the much longer viscous time, or a statistical closure for arbitrary turbulent forcing.

## Reproduction

Read [the proof](submission/solution.md) for the estimates. Run Python 3 on verify.py from submission/ to compare the exact amplitude equations and the averaged stresses and check the limiting work against viscosity.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

S. Gomé and A. Frishman, [Waves maintain large-scale 2D flows in rotating turbulence and cause their demise](https://arxiv.org/abs/2509.18323), for the wave-to-condensate mechanism and the quasilinear setting. Here a deterministic packet permits explicit error bounds and a calculation of the limiting work.

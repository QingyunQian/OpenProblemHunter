# PC-13642 · A stress criterion for Gaussian filtering of turbulent forecasts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013642/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Gaussian attenuation corresponds to a specific property of nonlinear uncertainty transfer. Relative to filtering the reference trajectory, the extra projected force must act like a Laplacian with the same time-dependent coefficient on every wavenumber. A residual estimate quantifies departures from that condition. Random relative advection with many weak increments supplies one physical realization.

Run `python3 -B verify.py` with NumPy and SciPy. The included 33-trajectory Galerkin experiment checks the shell budget and a cross-band prediction on a modest grid. It is a finite-resolution illustration. The full-field criterion is analytical and does not require a turbulence closure.

## Sources and scope

- [Vela-Martín, The uncertainty cascade in isotropic turbulence](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/uncertainty-cascade-in-isotropic-turbulence/D5A3EB00170F36B52136A729ECF25224), §§2–3, on the forcing, ensemble construction and Gaussian filtering observation.
- [Random sweeping discussion, §3.3](https://arxiv.org/pdf/2205.02588) and [Gorbunova et al., Spatio-temporal correlations in 3D homogeneous isotropic turbulence](https://arxiv.org/abs/2102.02858), for the related two-time decorrelation mechanism. The ensemble here is at a common forecast time.

Text and data CC BY 4.0. Code Apache-2.0.

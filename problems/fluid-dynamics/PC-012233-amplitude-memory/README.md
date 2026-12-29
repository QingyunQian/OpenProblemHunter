# PC-12233 · Radial transfer and the crossover of Fourier velocity magnitudes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012233/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

An exact modal budget isolates nonuniform advection. Two forced three-dimensional Navier–Stokes calculations resolve the sign change of the transfer covariance, the peak of the logarithmic decay rate, and subsequent near-exponential windows.

Fast replication uses `python3 -B quick.py` and `python3 -B quick.py --alternate` on the saved tabulations, with NumPy. Compare [main summary](quick.txt) and [alternative summary](quick--alternate.txt). The alternative full simulation runs with `python3 -B alternate.py` and is recorded in [alternate.txt](alternate.txt). The two simulations use different random fields, viscosities, time steps and averaging windows. Each may take several CPU minutes. Turbulent trajectories can diverge between numerical environments.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy, OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Gorbunova et al., §III C and Figs. 10–12](https://arxiv.org/pdf/2102.02858) report the modulus crossover and the minimum of the signed log derivative. [Canet's functional renormalisation group review](https://arxiv.org/abs/2205.01427) supplies the wider context of space-time correlations. The modulus budget below uses direct projection of the governing equation.

Text and data CC BY 4.0. Code Apache-2.0.

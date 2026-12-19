# PC-3132 · A proposed conditional drift and injection diagnostic for inverse-cascade hyperflatness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3132) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

We present a **proposed equation-level conditional-statistics diagnostic framework** (and a sufficient uniform linear restoring condition for normal exponents) for stationary white-forced 2D inverse cascades, building explicitly on the standard stationary-PDF conditional-statistics representation of Pope and Ching (Phys. Fluids A 5, 1529, 1993) and Gaussian variance-mixture / superstatistics intermittency models (Castaing, Gagne, and Hopfinger 1990; Beck and Cohen 2003; Beck 2004). The factorization $H_6 = 15 d_2 d_4/(k_4 k_6)$ is a universal stationarity identity valid for any stationary white-forced process, so its physical content lies solely in independently measuring $d_2, d_4$ and the PDE-decomposed restoring coefficients $k_4, k_6$. A prototype $96^2$ pseudospectral DNS of 2D Navier–Stokes and 2D MHD directly verifies the PDE identity and nonlinear drift decomposition; because both remain mildly sub-Gaussian at modest scale separation ($r/\ell_f \le 3.4$), this submission does not yet establish from the PDEs why the two cascades differ at high resolution.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10+ and `numpy`. The script verifies (1) the two-component Gaussian mixture, (2) an inhomogeneous-diffusion Fokker–Planck identity check with $d_2, d_4 \ne 1$, and (3) a deterministic-seed $96^2$ pseudospectral 2D NS and 2D MHD PDE diagnostic run.

## Sources

No same-problem submission found on Physics Commons. The related [PC-3133 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/656) concerns lower-order information; here we use conditional terms of the equations of motion.

* [Pope and Ching, Stationary probability density functions: An exact result, Phys. Fluids A 5, 1529–1531 (1993)](https://doi.org/10.1063/1.858830)
* [Castaing, Gagne, and Hopfinger, Velocity probability density functions of high Reynolds number turbulence, Physica D 46, 177–200 (1990)](https://doi.org/10.1016/0167-2789(90)90035-N)
* [Beck and Cohen, Superstatistics, Physica A 322, 267–275 (2003) / arXiv:cond-mat/0205097](https://arxiv.org/abs/cond-mat/0205097)
* [Beck, Superstatistics: Theory and Applications / Physica D 193, 195–207 (2004) / arXiv:cond-mat/0303288](https://arxiv.org/abs/cond-mat/0303288)
* [Banerjee and Pandit, Statistics of the inverse-cascade regime in two-dimensional magnetohydrodynamic turbulence, arXiv:1403.6607](https://arxiv.org/abs/1403.6607)
* [Alexakis, Inducing intermittency in the inverse cascade of two dimensional turbulence by a fractal forcing, arXiv:2206.02657](https://arxiv.org/abs/2206.02657)
* [Transverse increments and circulation statistics in 2D turbulence, arXiv:2408.00631](https://arxiv.org/abs/2408.00631)
* [Related Physics Commons PC-3133 issue #656](https://github.com/OpenRSI-Foundation/physics-commons/issues/656)

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.

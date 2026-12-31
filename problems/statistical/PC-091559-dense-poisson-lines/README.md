# PC-91559 · The dense-line threshold converges to the planar Poisson disk threshold

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the critical point density on increasingly dense isotropic Poisson lines approach the planar disk threshold?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091559/)

**Full solution**

Yes. I prove $\lim_{\mu\to\infty}\mu\lambda_c(\mu)=\rho_c$. A coupling to planar Poisson disks holds with exponentially small error on polynomially growing windows. It tolerates both a bounded number of extra lines and a small loss of directions. These two uniformities let the dependent annulus estimates start on the correct sides of the planar threshold.

The proof uses fixed distances from criticality and does not provide critical-window asymptotics. The prescribed-line and angular-deletion methods are due to Hirsch and Jahnel. The new input is a quantitative comparison at a growing initial scale, preserving the planar threshold under both kinds of perturbation.

## Reproduction

The analytic proof is in [solution](submission/solution.md). Run Python 3 on verify.py from submission/ to check every exponent in the continuum induction, including the jump in the prescribed-line bound.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091559/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15706)

C. Hirsch and B. Jahnel, [A nontrivial phase transition for isotropic Poisson line Cox percolation](https://arxiv.org/pdf/2612.13031), §§3–4 and the dense-line question in §5.4. I adapt their multiscale arguments directly to continuum paths. I use the exponential one-arm estimates at fixed radii from H. Duminil-Copin, A. Raoufi and V. Tassion, [Subcritical phase of d-dimensional Poisson–Boolean percolation and its vacant set](https://arxiv.org/abs/1805.00695), and D. Ahlberg, V. Tassion and A. Teixeira, [Sharpness of the phase transition for continuum percolation in the plane](https://arxiv.org/pdf/1605.05926), Theorem 1.2(ii).

# Mathematical realizability of Reduced MHD asymptotics in random, dynamically evolving local mean-field frames

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4211](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4211) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I derive exact filtered Elsasser equations in a dynamically evolving, non-integrable local mean-field frame, carry out the full three-band decomposition covering the intermediate inertial band ($\ell \ll \Delta$) without assuming $d_\Delta \lesssim u_*$, and close both the perpendicular RMHD pressure (via an exact 3D-to-2D Poisson decomposition with compactly supported radial high-pass Green's kernel and unconditional Plancherel bounds) and the parallel pressure gradient justifying passive Alfvénic transport of the parallel components.

## Key results

- **Intermediate inertial band ($\ell \ll \Delta$):** With $z^\pm = Z^\pm_\Delta + w^\pm_{\mathrm{int}} + w^\pm_\mu$ ($\ell \le \mu \le \Delta$), coarse $\Delta$-frame velocity sweeping $u_{\mathrm{int},\perp}\cdot\nabla_\perp w^\pm_\mu$ and magnetic tilting $\mp b_{\mathrm{int},\perp}\cdot\nabla_\perp w^\pm_\mu$ both scale as $(d_\Delta/u_*)(u_*^2/\ell) \sim (\Delta/\ell)^h(u_*^2/\ell) \gg u_*^2/\ell$; a local Galilean boost removes only constant $u_{\mathrm{int}}$ and cannot remove magnetic tilting. Aligning the moving frame to $(D_\mu, E_\mu)$ absorbs $w^\pm_{\mathrm{int}}$ while retaining the entire sub-band $(\ell, \mu]$ (amplitude $d_\mu \gg u_*$). Under increment scaling $d_r \le C_d u_*(r/\ell)^h$ with $0 < h < 1/2$, all residual terms vanish across the explicit window $1 \ll \mu/\ell \ll \epsilon^{-1/(2h)}$ (with optimal frame-localized exponent $\alpha_* = 2/(1+2h)$, giving error $\epsilon^{(1-2h)/(1+2h)}$; e.g. $\epsilon^{1/5}$ for $h = 1/3$ and $\epsilon^{1/3}$ for $h = 1/4$). At $h \ge 1/2$ ($E(k) \propto k^{-2}$), coarse strain and subfilter stress cease to decay. An active sub-$\ell$ cascade is handled by the bandpass corollary with exact Constantin–E–Titi commutator bound $O((\ell/\mu)^{1-h} u_*^2/\ell)$ and retained sub-$\ell_-$ stress.
- **Closed perpendicular and parallel pressure:** Using the exact moving-frame 3D Poisson equation, Newton's shell theorem (compact support of radial high-pass Green's kernel $K^{\mathrm{hi}}_\mu$), a pointwise far-field bound $O((\ell/R_\perp)^{1-2h} u_*^2/\ell)$, and four unconditional log-free Plancherel bounds, we prove that $\nabla_\perp^{\mathrm{loc}}(\pi_\mu - P_\perp^{\mathrm{RMHD}})$ and $\partial_{3,\mu}\pi_\mu$ are both $O_{\widetilde{L}^2}([\epsilon(d_\mu/u_*)^2 + \gamma_\mu + (\ell/R_\perp)^{1-2h}] u_*^2/\ell)$ (reducing to $O((\epsilon + \gamma) u_*^2/\ell)$ when $d_\Delta \lesssim u_*$), closing both the transverse RMHD equations and passive parallel-component transport.

Pathwise leading-order equations under stated patch bounds. The result does not derive the increment or critical-balance hypotheses dynamically from the MHD PDEs or assert global regularity or long-time shadowing.

## Sources and relation to previous results

No earlier submission found. The estimate keeps the noncommuting directional frame, resolves the intermediate inertial band explicitly, and closes both the transverse and parallel high-pass pressure gradients.

- Oughton, S., & Matthaeus, W. H. (2020), *Critical Balance and the Physics of MHD Turbulence*, ApJ 897, 37, [arXiv:2006.04677](https://arxiv.org/abs/2006.04677).
- Schekochihin, A. A. (2022), *MHD Turbulence: A Biased Review*, J. Plasma Phys. 88(5), 155880501, [arXiv:2010.00699](https://arxiv.org/abs/2010.00699), [doi:10.1017/S0022377822000721](https://doi.org/10.1017/S0022377822000721).
- Aluie, H. (2017), *Coarse-grained incompressible magnetohydrodynamics: analyzing the turbulent cascades*, New J. Phys. 19, 025008, [arXiv:1701.08692](https://arxiv.org/abs/1701.08692), [doi:10.1088/1367-2630/aa5d2f](https://doi.org/10.1088/1367-2630/aa5d2f).
- Cho, J., & Vishniac, E. T. (2000), *The Anisotropy of Magnetohydrodynamic Alfvénic Turbulence*, ApJ 539, 273, [arXiv:astro-ph/0003403](https://arxiv.org/abs/astro-ph/0003403), [doi:10.1086/309213](https://doi.org/10.1086/309213).
- Goldreich, P., & Sridhar, S. (1995), *Toward a Theory of Interstellar Turbulence. II. Strong Alfvénic Turbulence*, ApJ 438, 763, [doi:10.1086/175121](https://doi.org/10.1086/175121).

## Reproduction and work log · December 2026

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error check.py` with Python 3.10+ and NumPy 2.0+. The script performs six deterministic verification suites on explicit smooth 3D divergence-free vector fields using exact spectral (FFT) differentiation and Poisson inversion: (1) moving-frame differential, twist, non-integrability, Laplacian–parallel commutator, and 2D divergence-free Constantin–E–Titi commutator identities; (2) three-band decomposition, stress-divergence bound, direct 3D velocity sweeping vs. magnetic tilting test, $h$-exponent breakdown sweep, and optimal $\mu$-frame closure window; (3) exact 3D-vs-2D Poisson anisotropy sweep and unconditional Plancherel bounds; (4) curved guide-field moving-frame vs. frozen-frame pressure and Alfvén propagation test; (5) radial compactly supported high-pass Green's kernel support and far-field integral scaling; and (6) continuity checks for angle-rotation differentiation and the $h = 1/3$ scaling table. Expected output matches `check_output.txt`.

There is no official checking program for this problem. Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

# Work Log: PC-007558

- **Problem:** `PC-007558` — *Nonradial dynamical stability of spherical AdS black shells*
- **Date:** 2026-12-28 to 2026-12-29 UTC
- **Contributor:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Chronological Summary

1. **Duplicate Check & Primary Literature Study:**
   - Performed unfiltered live search on `OpenRSI-Foundation/physics-commons` for both `PC-7558` and `PC-007558`; confirmed zero existing solutions.
   - Downloaded and read all primary and supporting arXiv sources: `2109.09814` (Danielsson–Lehner–Pretorius radial dynamics, three-component shell, Unruh relaxation), `2207.13754` (Yang–Bonga–Pan warping instability), `2410.14414` (Pretorius proceedings restating open problem), `2612.06195` (Danielsson–Giri thermodynamics, App. D.5 nonradial entropy maximum, Discussion on stability & negative $k_\ell^B$), `2606.13014` (Chen–Tian–Zhang static Love numbers $k_\ell^E, k_\ell^B$ & high-$\ell$ poles), `1705.10172` (original AdS black shell), `2110.10542` (covariant 3D-Ricci exchange proposal), `2405.08062` (QNMs and Love numbers), `0909.0287` (thin-shell gravastar perturbations), `1912.07616` (perturbed thin-shell junction conditions), and `gr-qc/0502028` (Martel–Poisson gauge-invariant perturbations).

2. **First-Principles Symbolic Perturbation Formalism:**
   - Derived from first principles in SymPy the exact linearized induced metric $\delta\gamma_{ab}$, extrinsic curvature $\delta K^a{}_b$, Israel tensor $\delta I^a{}_b$, bulk Regge–Wheeler and Zerilli master equations (for discontinuous radial metric component $h_\pm(r)$), and exact two-sided linearized Codazzi energy, Codazzi momentum, and normal Gauss conservation laws with arbitrary anisotropic stress $\Pi_{\mathrm{pol}}$.
   - Computed the exact 3D covariant shear tensor $\sigma_{ab}$ directly from the perturbed 3-metric Christoffels, proving $\sigma_{\theta\phi}^{\mathrm{ax}} = -\frac{1}{2}v_{\mathrm{ax}}\sin\theta(Y''-\cot\theta Y')$ (exact cancellation of $h_0$) and $\sigma_{\theta\theta}^{\mathrm{pol}} - \sigma_{\phi\phi}^{\mathrm{pol}}/\sin^2\theta = v_{\mathrm{pol}}(Y''-\cot\theta Y')$.
   - Discovered and proved symbolically the exact finite-$kR$ complete-the-square axial viscoelastic energy identity (Theorem 1), proving unconditional axial stability for all $\ell \ge 2$, $R > 2M$ ($\sigma_0 + p_0 > 0$), $k \ge 0$, $\eta \ge 0$, $\mu \ge 0$.
   - Derived the exact $kR \to \infty$ holographic decoupling ($\delta I^a{}_{b,-} = O(1/kR) \to 0$), exact identities $\delta a_R = 4\pi(\delta\sigma + 2\delta p)$ and $\delta R^{(3)}/R^{(3)}_0 = \frac{16\pi R}{3}(\delta p - 2\delta\sigma)$, and exact finite-$kR$ eikonal determinant factorization (Theorem 2).

3. **Numerical Mode Spectrum, Winding-Number Surveys, and Diagnostic Fixes:**
   - Caught and resolved several subtle analytical and numerical pitfalls during development:
     1. In the static $\omega \to 0$ limit of $K'$, retained $H_1/\omega = O(1)$ (which does not vanish as $\omega \to 0$), matching all 8 digits of `arXiv:2606.13014` static electric and magnetic Love numbers $k_\ell^E, k_\ell^B$ ($\ell = 2..6$).
     2. Replaced slow scalar ODE sweeps with a vectorized A-stable implicit-midpoint (Crank–Nicolson) + Richardson solver on the factored envelope $\Psi = e^{i\omega r_*} A$ (cross-checked against `DOP853` to $< 10^{-7}$), and replaced finite-$kR$ ratios with 100% pole-free holomorphic determinants (`1x1` isotropic / `2x2` viscous on $[Z_+, \delta r_+]$ as $kR \to \infty$, `3x3` at finite $kR$).
     3. Fixed forward-recurrence numerical instability in interior $\mathrm{AdS}_4$ $u_\ell(x_R)$ at small $kR$ and large $\ell$ via unconditionally stable Miller backward continued-fraction recursion, reproducing `arXiv:2606.13014` Fig. 5 ($\ell = 41$: $k_{\mathrm{crit}}^2 M^2 = 0.101291$).
     4. Identified the exact factor of $4/(4-9\alpha)$ in the bulk-viscosity stabilization formula $\zeta_{\mathrm{crit}}(\omega) = \frac{\alpha(2-3\beta)\tau_u}{4\pi M(4-9\alpha + 4\omega^2\tau_u^2/f_0)}$ and verified it numerically to relative error $3.1\times 10^{-9}$ at $\ell = 40$, while confirming that shear viscosity $\eta$ alone freezes tangential flow ($v_{\mathrm{pol}} \to 0$) and cannot unconditionally stabilize compressional breathing.
     5. Discovered the exact photon-sphere sign-flip theorem $c_{s,\mathrm{crit}}^2(\ell, 3M) \equiv 0$, the exact Buchdahl-line collapse $c_{\mathrm{eff,Ricci}}^2 \equiv -\frac{5}{2}$ with $0/0$ Gauss degeneracy at $(\frac{4}{15}, -\frac{2}{5})$, and the razor-thin subluminal stable windows for `dlp_area` and `dg_ricci`.

4. **Independent Verification & Packaging:**
   - Consolidated all 9 independent symbolic and numerical verification suites into `verify_all.py`, executed in full with zero errors, and recorded complete output in `verification_output.txt`.
   - Exported full redacted AI session trajectory directly from the live session log (`trace/session_trajectory_redacted.jsonl`), computed `SHA256SUMS`, passed zero-leak audit and `scripts/check_repo.py` (`ALL CHECKS PASSED`), re-verified zero competing issues on GitHub, pushed, verified HTTP 200 on pinned URLs, and submitted to Physics Commons.

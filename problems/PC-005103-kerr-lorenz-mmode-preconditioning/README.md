# PC-005103: Complex shifts and domain layouts for strong-field Kerr gravitational $m$-mode solves

- **Physics Commons ID:** `PC-005103` (`PC-5103`)
- **Domain:** Gravitation / black-hole perturbation theory / numerical relativity & gravitational self-force
- **Status:** Complete analytical explanation, constructive domain-layout & preconditioning prescription, and independent 6-suite 10-component Kerr 2D spectral DG verification (`ALL 6 VERIFICATION SUITES PASSED`).
- **Contributor:** Qingyun Qian (`QingyunQian`), The Hong Kong University of Science and Technology (Guangzhou)

## Summary of Main Results

1. **Five-Mechanism First-Principles Explanation** (Theorems 1–5 in `proof.md`):
   - **Exact Helical Light-Cylinder Coercivity Law (Theorem 1):** In the $t$-domain ($H = 0$), the $O(m^2)$ dispersion discriminant at the equator obeys the exact identity $D_{\mathrm{exact}}(r) \equiv [(r^2+a^2)\Omega - a]^2 - \Delta(r)(1 - a\Omega)^2 \equiv r^2 (g_{\mu\nu} k^\mu k^\nu)|_{\theta=\pi/2}$, whose roots outside $r_+$ satisfy the depressed cubic $\Omega^2 r^3 - (1 - a^2\Omega^2)r + 2M(1 - a\Omega)^2 = 0$. Strong-field orbits pinch the timelike-Killing corridor $(r_{\mathrm{LC}}^-, r_{\mathrm{LC}}^+)$ sharply around $r_0$ (down to $0.75M$ at $a/M = 0.99, r_0 = 1.6M$); any $t$-domain protruding outside $(r_{\mathrm{LC}}^-, r_{\mathrm{LC}}^+)$ becomes an indefinite Helmholtz cavity with phase $\Phi_t \propto m$.
   - **Polar Spin-Weight Singularity Amplification & 10-Component Non-Normality (Theorem 2):** Under `arXiv:2611.05259` Table I prefactors, $\boldsymbol{\beta}(r,z)$ carries an $O((1-z^2)^{-1})$ polar coupling matrix with exact spin-2 eigenvalues $\{0, \frac{4(m-1)}{r^2+a^2}, \frac{8m}{r^2+a^2}\}$. Crossing $r_{\mathrm{LC}}^+$ drives the regular spin-weight kernel through zero while the irregular sector stays $O(m N_z^2)$, exploding polar block condition numbers by up to $1,056\times$ over the scalar equation ($\kappa_{\mathrm{pole}} = 7.48\times 10^4$ vs $71.2$) and destabilizing additive Schwarz smoothing ($\rho_G = 1.83 > 1$).
   - **Compactified $\mathcal{I}^+$ Hankel Centrifugal Oscillations & High-Péclet $u$-Split Instability (Theorem 3):** Under $\sigma = 2r_u - r_u^2/r$, the subleading Hankel phase $\frac{\lambda_{\ell m}}{2m\Omega r}$ becomes a constant-frequency linear-in-$\sigma$ oscillation all the way to $\mathcal{I}^+$ with phase $\Phi_{u,\mathrm{Hankel}} \ge \frac{m+1}{2\Omega r_u}$. Splitting the $u$-domain creates high-Péclet interior faces ($\mathrm{Pe}(x) \propto x^{-2} \to \infty$) that degrade GMRES by $>7.5\times$ (`8` $\to$ `60+` iters).
   - **Mass-Matrix Unweighting Breakdown of SpECTRE's `ComplexShift` (Theorem 4):** Subtracting $-i c\mathbf{I}$ directly from the mass-weighted DG matrix (`ExplicitInverse.hpp:252`) injects an effective PDE shift $-i c / M_{pp} \propto -i c 4^L N^4 / (h_\sigma h_z)$ (reaching $-2527\,i$ already on coarse $N=4$ meshes), stalling GMRES at relative residual $0.08\text{–}0.20$ when $c \propto m^2\Omega^2$ at high $m$.
   - **Consistent Shifted-Operator Multigrid & Bianchi-Preserving Complex-Frequency Preconditioning (Theorem 5):** For forced wide $t$-domains ($\Phi_t > 0$), consistent shifted-operator multigrid (`ConsDiag_BT` or covariant `ConsBian_BT` at $\tilde\omega = \omega(1 + i\eta)$ preserving $\nabla^\nu \mathcal{E}(\tilde\omega) = \square(\tilde\omega)\nabla^\nu$) eliminates LHP Ritz eigenvalues and restores $10^{-10}$ convergence.

2. **Parameter-Free Prescription (`Corridor_BT`):**
   - Place $r_v = r_{\mathrm{LC}}^- + 0.30(r_0 - r_{\mathrm{LC}}^-)$ and $r_u = r_0 + 0.90(r_{\mathrm{LC}}^+ - r_0)$ strictly inside $(r_{\mathrm{LC}}^-, r_{\mathrm{LC}}^+)$ ($\Phi_t \equiv 0$, minimizing $\Phi_{u,\mathrm{Hankel}}$), keep a single $u$-domain radial block (`uL = 1`) with radial order $N_{\sigma, u} \ge \lceil \frac{e}{4}\Phi_{u,\mathrm{Hankel}} + 5 \rceil$, and pair $p$/$h$-multigrid + additive Schwarz smoothing with an exact radial Block-Tridiagonal Thomas coarse bottom solver (`shift = 0`).
   - Collapses polar condition numbers by $370\times\text{–}2,422\times$, clusters all Ritz eigenvalues within $|\lambda - 1| \le 0.05$ (`LHP = 0`), and converges to relative GMRES residual $\le 10^{-10}$ across all 24 tested Kerr configurations ($a/M \in [-0.6, 0.99]$, weak-field to near-ISCO, $m \in [1, 20]$).

## Files

- `proof.md` — Complete mathematical proofs, asymptotic derivations, constructive prescription, and full verification tables.
- `verify_all.py` — Standalone, self-contained Python (`numpy`/`scipy`) first-principles 10-component Kerr Lorenz-gauge 2D spectral DG solver and 6-suite verification harness.
- `verification_output.txt` — Verbatim stdout from running `verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the session transcript.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

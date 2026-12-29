# PC-012631: Internal-Flow Onset Versus Shape-Instability Onset in Plate-Confined 3D Isotropic Active Liquid-Crystal Droplets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

[PC-012631](https://openrsi.foundation/openrsi-physics/#commons/p/PC-012631) · full solution

## Overview

We solve the exact three-dimensional linearized active nematohydrodynamics stability problem for a quiescent, isotropic, shear-aligning extensile active liquid-crystal droplet of radius $R$ confined between two stationary parallel no-slip plates separated by gap $H$, immersed in a passive Newtonian fluid of matched viscosity $\eta$ and surface tension $\gamma$, **without invoking the thin-gap lubrication approximation**.

Key results (in dimensionless groups $\alpha = \lambda\tau_{\mathrm{LC}}/\tau_a > 1$, $\Gamma = \gamma\tau_{\mathrm{LC}}/(\eta\ell)$, length unit $\ell = \sqrt{K/A_0} = \sqrt{D_Q\tau_{\mathrm{LC}}}$):

1. **Exact 3D Energy & Bifurcation Theorems**: Shape-preserving ($h \equiv 0$) 3D eigenmodes have strictly real spectra and satisfy an exact Rayleigh-quotient variational principle; every oscillatory/Hopf mode ($\mathrm{Im}\,\omega \neq 0$) obeys exact capillary–order equipartition $4\lambda\,\mathcal{E}_{\mathrm{cap}}[h] = a\|\mathbf{Q}\|^2$ (verified to $4.32 \times 10^{-16}$); every real unstable mode satisfies $\omega\tau_{\mathrm{LC}} < \alpha - 1$; and interfacial shape instability splits cleanly into a **$\gamma$-independent stationary internal-shear pitchfork branch** ($\mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}$, active for all $\alpha > 1$) and a **$\gamma$-dependent active-capillary Hopf branch** ($\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}$, requiring $\alpha > 1 + \eta_{\mathrm{ext}}/\eta = 2$ and $H > H_{\mathrm{Hopf}}^{\min}(\alpha)$).
2. **Responsible 3D Internal-Circulation Eigenmode**: Across all plate-confined droplets ($R/H \gtrsim 0.33$ for both free-anchoring $\partial_z\mathbf{Q} = 0$ and zero-order-parameter $\mathbf{Q} = 0$ plates, and across the entire $(R, H)$ plane for $1 < \alpha \le 2$), spontaneous internal circulation in shape-stable droplets is driven by the **3D $m = 0$ even-vertical-parity purely azimuthal swirl mode** $\mathbf{u} = (0, u_\theta(r,z), 0)$ ($p \equiv 0, h \equiv 0$). Its neutral curve $\mathcal{C}_{\mathrm{flow}}$ has exact asymptotes $R_{\mathrm{swirl}}^{\mathrm{2D}} = j'_{2,1}\ell/\sqrt{\alpha - 1} \approx 3.05424\,\ell/\sqrt{\alpha - 1}$ ($H \gg R$) and $H_{\mathrm{flow}}^{\mathrm{F}}(\infty) = \pi\ell/\sqrt{\alpha - 1}$ ($R \gg H$, free plates), while Dirichlet plates exhibit a finite-wavenumber cellular swirl instability ($k_h^* H \approx 2.66$, $\kappa_0 H < 2\pi$) and an edge-enhanced non-monotonic dip near $R/H \approx 1.5$. In extreme slender tall columns ($R/H \lesssim 0.25, \alpha > 2$), vertical convective rolls ($m = 0$ odd poloidal near $R/H \approx 0.20$, then the exact $m = 1$ axial dipolar shear roll with $\alpha_c(H\to\infty) = 2$ for $R/H \lesssim 0.12$) overtake swirl.
3. **Exact $(R, H)$ Region $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}}$**: In Regime I ($1 < \alpha \le 2$, any $\Gamma > 0$) and Regime II with $\Gamma > \Gamma_{\mathrm{cross}}(\alpha)$, $\mathcal{C}_{\mathrm{flow}}$ lies strictly inside $\mathcal{C}_{\mathrm{shape}}$ across the entire plate-confined $(R, H)$ plane. In Regime II with low surface tension ($\alpha > 2, \Gamma < \Gamma_{\mathrm{cross}}(\alpha)$), $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}$ crosses $\mathcal{C}_{\mathrm{flow}}$ at a codimension-2 gap height $H_\times(\alpha, \Gamma)$, leaving $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}}$ cleanly in the confined band $H_{\mathrm{flow}}(R) < H < H_\times$ and $R_{\mathrm{flow}}(H) < R < R_{\mathrm{shape}}(H)$.

## Contents

- [proof.md](proof.md) — Complete analytical derivations, theorems, exact asymptotics, and 3D phase-diagram tables.
- [verify_all.py](verify_all.py) — Self-contained 8-suite Python/NumPy/SciPy verification program implementing the pole-regular helical spin-factored $\mathbb{P}_M - \mathbb{P}_{M-2}$ 3D spectral collocation solver.
- [verification_output.txt](verification_output.txt) — Deterministic full execution log of all 8 verification suites (`ALL 8 VERIFICATION SUITES PASSED`).
- [log.md](log.md) — Concise research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all archived files.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify_all.py
```

Requires Python 3.10+, NumPy, and SciPy. Runs all 8 independent verification suites deterministically (~2 minutes on 8 CPU cores).

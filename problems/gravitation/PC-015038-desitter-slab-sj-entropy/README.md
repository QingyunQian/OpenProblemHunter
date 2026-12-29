# PC-015038: Continuum Sorkin–Johnston Spectrum and Spacetime Entanglement Entropy of the de Sitter Slab Wedges

**Status:** Solved (analytic proof + 7-suite independent numerical verification)
**Field:** Gravitation (`PC-015038`)
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Overview

We solve the continuum Sorkin–Johnston (SJ) spectral and spacetime entanglement entropy problem for a free, massless, conformally coupled scalar field on the four-dimensional global de Sitter finite time-symmetric slab $M = [-T_{\max}, T_{\max}] \times S^3$ ($0 < T_{\max} < \pi/2$), restricted to the hyper-hexagonal static-observer wedge $\mathcal{O} = D_M(\Sigma_0) = \{0 \le \chi \le \frac{\pi}{2} - |T|,\, |T| \le T_{\max}\}$.

### Main Results

1. **Exact Reduction of $i\hat{\Delta}_{\mathcal{O}}$ and Projected Sorkin Entropy (Theorem 1):**
   Using conformal rescaling, $SO(3)$ harmonic decomposition, microcausality under equatorial reflection $R:\chi \mapsto \pi - \chi$, and a Gibbs-free mixed hemisphere basis (Dirichlet for time-odd modes, Neumann for time-even modes), the 4D continuum eigenproblem $i\hat{\Delta}_{\mathcal{O}}\psi = \lambda\psi$ reduces identically to the singular-value decomposition $\mathbf{K}_{\mathrm{mix}}^{(\ell)} = (\mathbf{B}_N^{(\ell)})^{1/2}\mathbf{T}_\ell (\mathbf{A}_D^{(\ell)})^{1/2} = \mathbf{V}_\ell \mathbf{\Lambda}_\ell \mathbf{U}_\ell^\top$ with closed-form Cauchy overlap matrix $(\mathbf{O}_\ell)_{ab} = \alpha_a^{(\ell)}\beta_b^{(\ell)}/(\omega_a^2 - \tilde{\omega}_b^2)$ and closed-form elementary time integrals $J_m(\tau)$. The projected Sorkin generalized eigenproblem on $|\lambda_{\mathcal{O}}| \ge \lambda_{\min}$ reduces exactly to $\nu_{\ell, j} = \sqrt{\operatorname{eig}(\tfrac{1}{4}\mathbf{M}_S^{(\ell)}\mathbf{M}_C^{(\ell)})}$ with absolutely convergent matrix elements for both the slab SJ state $W_{\mathrm{SJ}}^{(M)}$ and Bunch–Davies vacuum $W_{\mathrm{BD}}$.

2. **UV Spectral Asymptotics of $i\hat{\Delta}_{\mathcal{O}}$ (Theorem 2):**
   - **4D Lorentzian Weyl Law:** $N_{\mathcal{O}}(\lambda) \sim \frac{\mathcal{W}(T_{\max})}{3 H^6 \lambda^3}$, where $\mathcal{W}(T_{\max}) = \frac{2}{\pi}\int_0^{\pi/2}\sin^2\chi\,d\chi\int_0^1 du\,[\tau_{\mathrm{eff}}(\chi, u; T_{\max})]^3$, with $\mathcal{W} \sim \frac{1}{2}T_{\max}^3$ ($T_{\max}\to 0$) and $\mathcal{W} \sim \frac{1}{2\pi}\ln(\tan T_{\max}) + 0.09283$ ($T_{\max}\to\pi/2$).
   - **Maximal-$\ell$ Edge Ridge:** $\lambda_{\ell, 1} \sim c_{\max}(T_{\max})/[H^2(\ell + \tfrac{1}{2})]$, with $c_{\max} = \frac{1}{2}$ for $T_{\max} \ge \arctan(1/\sqrt{2})$ and $c_{\max} = \tan T_{\max}\sqrt{1 - \tan^2 T_{\max}}$ below it.
   - **Exact Near-Horizon Rindler Spectrum:** $\lambda_{\mathrm{Rindler}}(p, \ell) = p/[H^2(\ell + \tfrac{1}{2})^2]$ via exact Kontorovich–Lebedev modified Bessel integration, imposing a boost-frequency cutoff $p \ge p_{\min} = H^2\lambda_{\min}(\ell + \tfrac{1}{2})^2$ and a $p$-independent tortoise length $\Delta r_* = \frac{1}{2}\ln(1/(H^2\lambda_{\min})) + \ln(\tan T_{\max}/(2x))$.

3. **Leading Cutoff Scaling, Exact Coefficient, and Horizon-Area Dependence of $S(\lambda_{\min})$ (Theorem 3):**
   With horizon area $A_H = 4\pi/H^2$, as $\hat{\lambda}_{\min} = H^2\lambda_{\min} \to 0$:
   $$S_{\mathrm{SJ}}(\lambda_{\min}; H, T_{\max}) \sim C_{\mathrm{SJ}}(T_{\max})\,\frac{1}{H^2\lambda_{\min}}\ln\!\left(\frac{1}{H^2\lambda_{\min}}\right) = \frac{C_{\mathrm{SJ}}(T_{\max})}{4\pi}\,\frac{A_H}{\lambda_{\min}}\ln\!\left(\frac{A_H}{4\pi\lambda_{\min}}\right),$$
   where $C_{\mathrm{SJ}}(T_{\max}) = C_{\mathrm{hor}} + C_{\mathrm{echo}}(T_{\max}) + C_{\mathrm{cap}}^{\mathrm{SJ}}(T_{\max})$:
   - Universal $T_{\max}$-independent horizon-area constant (shared with Bunch–Davies $W_{\mathrm{BD}}$): $C_{\mathrm{hor}} = \frac{3\zeta(3)}{8\pi^3} \approx 0.0145381$.
   - Non-Hadamard cross-equator slab-SJ temporal-echo coefficient (absent in $W_{\mathrm{BD}}$): $C_{\mathrm{echo}}(T_{\max})$ given in closed integral form, with $\lim_{T_{\max}\to 0^+} C_{\mathrm{echo}} = \frac{2\ln 3 - 1}{32\pi} \approx 0.0119090$ and $C_{\mathrm{echo}} \sim \frac{1}{16\pi\cos^2 T_{\max}}$ as $T_{\max} \to \pi/2$.
   - Internal flat-cap spectral-truncation coarse-graining terms $C_{\mathrm{cap}}^{\mathrm{SJ}}(T_{\max})$ and $C_{\mathrm{cap}}^{\mathrm{BD}}(T_{\max})$ (with $C_{\mathrm{cap}}^{\mathrm{BD}} \to 0$ as $T_{\max}\to\pi/2$).

   Thus, at fixed $T_{\max}$, $S_{\mathrm{SJ}}(\lambda_{\min})$ scales linearly with $A_H/\lambda_{\min}$ up to $\ln(A_H/(4\pi\lambda_{\min}))$, **not** as the bulk Weyl mode count $\lambda_{\min}^{-3}$. However, unlike Bunch–Davies (which converges to the purely universal horizon law $C_{\mathrm{hor}}$ as $T_{\max}\to\pi/2$), the sharp-slab SJ state is dominated at large $T_{\max}$ by its non-local bulk temporal-echo contribution $C_{\mathrm{echo}}(T_{\max})$ (already $9.1\times$ larger than $C_{\mathrm{hor}}$, with total $C_{\mathrm{SJ}}/C_{\mathrm{hor}} \approx 10.7\times$, at $T_{\max} = 1.2$).

4. **Continuum Replacement for Causal-Set Double Truncation (Theorem 4):**
   The exact parameter-free mode-count ratio $N_{\mathcal{O}}(\lambda_{\min})/N_M(\lambda_{\min}) = \mathcal{W}(T_{\max})/\tan^3 T_{\max}$ equals $0.01443$ at $T_{\max} = 1.2$ ($8.3\times$ smaller than the heuristic proxy $(V_{\mathcal{O}}/V_M)^{3/4} = 0.1197$ in `arXiv:2008.07697`), explaining both the truncation mismatch and the $5$–$10\times$ entropy excess over Bekenstein–Hawking reported in causal-set simulations.

## Files

- `proof.md` — Complete analytical proofs of Theorems 1–4, asymptotic derivations, and verified references.
- `verify_all.py` — Self-contained 7-suite Python/NumPy/SciPy verification script.
- `verification_output.txt` — Exact stdout log from running `verify_all.py`.
- `log.md` — Research progression, false starts caught and resolved, and verification audit trail.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported from the solving session transcript.
- `SHA256SUMS` — SHA-256 checksums for all committed files.

## Reproducing the Verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

# PC-015500 · Spatial phase stiffness in the localized-boson regime of the two-dimensional Yukawa–SYK model

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-015500) · **Complete analytical and real-space numerical solution**

We resolve the open problem posed by Li *et al.* (Phys. Rev. Lett. **133**, 186502 (2024), `arXiv:2406.07608`, p. 5) and Kryhin *et al.* (`arXiv:2606.23582`, Sec. VIII) by determining the exact spatially resolved equilibrium supercurrent $\mathbf{J}_{\mathrm{eq}}(\mathbf{r})$ and bulk superfluid stiffness $D_s^{\mathrm{phys}}$ under an infinitesimal static phase twist for a fixed disorder realization in the localized-boson regime of the 2D spatially disordered Yukawa–SYK model (explicitly treating both the Harris random-boson-mass formulation $\delta s(\mathbf{r})$ and the zero-mean random-Yukawa formulation $g'(\mathbf{r})$, as well as local BdG, full nonlocal pairing $V_{\mathrm{eff}}(\mathbf{r},\mathbf{r}')$, and retarded real-space Matsubara Eliashberg theory).

## Key Findings

1. **Exact Gauge-Invariant Linear Response & Collective Phase-Relaxation Schur Complement (Theorem 1):**
   - Exact time-reversal symmetry decouples amplitude and Hartree shifts at $O(A)$ ($\delta|\Delta_i| = O(A^2)$), while local $U(1)$ unitary gauge invariance proves the exact microscopic Ward identities $\mathcal{B} = -\frac{1}{2}\mathcal{K}^{\mathrm{bare}}\mathbf{D}$, $\mathcal{L} = \frac{1}{4}\mathbf{D}^T\mathcal{K}^{\mathrm{bare}}\mathbf{D}$, and $\mathcal{L}\mathbf{1} = \mathbf{0}$.
   - Minimizing the grand potential over the collective order-parameter phase $\boldsymbol{\theta}$ is algebraically equivalent to enforcing exact local current conservation $\nabla\cdot\mathbf{J}_{\mathrm{eq}} = \mathbf{0}$ (whereas the unrelaxed bare response violates $\nabla\cdot\mathbf{J}^{\mathrm{bare}} \neq 0$ and wildly overestimates stiffness). The physical bulk stiffness is the exact Schur complement
     $$D_{s,xx}^{\mathrm{phys}} = D_{s,xx}^{\mathrm{bare}} - \frac{1}{N_s}\mathbf{b}_x^T\mathcal{L}^+\mathbf{b}_x \le D_{s,xx}^{\mathrm{bare}},$$
     verified against fully self-consistent nonlinear complex BdG finite-twist derivatives to $< 10^{-8}$ (Suite 1).

2. **Discrete Hodge Sector Separation, Unconditional Nonlocal Cut-Set Bounds, Local Thomson–Dirichlet Hierarchy & Envelope Theorem (Theorem 2):**
   - On a 2D tight-binding lattice, $\mathcal{K}^{\mathrm{bare}}$ carries negative orbital-paramagnetic eigenvalues strictly in the transverse magnetic-flux curl sector $\operatorname{Im}(\mathbf{C}^T)$, while the phase Hessian $\mathcal{L} \succeq 0$ is strictly positive semidefinite.
   - This yields an **unconditional exact nonlocal dual-cut upper bound** $D_{s,xx}^{\mathrm{phys}} \le \frac{L_x}{L_y}\mathbf{1}_\Gamma^T\mathcal{K}^{\mathrm{bare}}\mathbf{1}_\Gamma$ for every unwrapped $(w_x=0, w_y=1)$ co-boundary cut $\Gamma$, proving nonperturbatively that isolated strong-pairing puddles cannot elevate $D_s^{\mathrm{phys}}$ above inter-puddle weak links.
   - The Envelope Theorem $\delta D_{s,xx}^{\mathrm{phys}} = \frac{1}{N_s}(\mathbf{a}^*)^T\delta\mathcal{K}^{\mathrm{bare}}\mathbf{a}^*$ explains why strengthening phase-rigid cores ($\mathbf{a}^* \to 0$) saturates whereas adding the same pairing weight to weak-link bottlenecks yields far larger gain (Suite 3B-2).

3. **Spatial Anatomy vs. Boson Mode Positions $\mathbf{r}_\alpha$, Energies $e_\alpha$, Extents $\xi_\alpha$, and Retarded $1/Z(\mathbf{r})$ vs. $\Delta(\mathbf{r})$ Inversion (Theorems 3 & 4):**
   - In the diffusive/thermal focusing regime ($\rho = \kappa_{\mathrm{in}}/\kappa_{\mathrm{out}} > 1$), each localized-boson puddle creates a 2D dipole pattern: core current enhancement bounded by $J_{\mathrm{core}}/J_{\mathrm{bg}} \le 2\rho/(\rho+1) < 2$, interior phase-gradient expulsion $a_{\mathrm{core}}/a_{\mathrm{bg}} \approx 2/(\rho+1) \to 0$, fore/aft longitudinal focusing, transverse flank shadowing, Maxwell–Garnett bulk saturation, ultra-soft lattice bipolaron turnover ($J_{\mathrm{core}}/J_{\mathrm{bg}} < 1$ at $U_{\mathrm{peak}} \gtrsim 4t$), and a non-monotonic dipolar focusing peak at $\xi_\alpha^* \sim 1.5\text{–}2.2\,a$ (Suites 3A, 6B).
   - In **retarded real-space Matsubara Eliashberg theory**, soft localized boson modes enhance both $\Delta(\mathbf{r})$ and quasiparticle mass $Z(\mathbf{r}) = 1 + \lambda_{\mathrm{loc}}(\mathbf{r})$. By the local Nam–Eliashberg kernel, in the **clean low-$T$ limit** ($\Gamma = 0$), $D_s^{\mathrm{loc}}(\mathbf{r}) \to \rho_{\mathrm{tr}}(0)/Z(\mathbf{r})$, so heavy mass-enhanced boson cores **expel supercurrent** around their flanks ($J_{\mathrm{core}}/J_{\mathrm{bg}} < 1$, $J_{\mathrm{side}}/J_{\mathrm{bg}} > 1$, $\operatorname{corr}(|\mathbf{J}_{\mathrm{eq}}|, Z) < 0$). Turning on elastic electron disorder $v(\mathbf{r})$ ($\Gamma \gg Z\Delta$) cancels $Z_n(\mathbf{r})$ identically (Mattis–Bardeen limit $D_s^{\mathrm{loc}} = \pi\sigma_n\Delta\tanh(\Delta/2T)$) and **inverts** the exact same boson mode back to core current focusing ($J_{\mathrm{core}}/J_{\mathrm{bg}} > 1$; Suites 5A–5B, 6A).

4. **Resolution of Puddle Enhancement vs. Weak-Link Limitation via 2D Percolation (Theorem 5):**
   - Governed by the puddle overlap parameter $\eta_{\mathrm{ov}}(T) = \pi n_{\mathrm{loc}} R_{\mathrm{eff}}^2(T)$ relative to the 2D continuum disk percolation threshold $\eta_c \approx 1.128$: for $\eta_{\mathrm{ov}} < \eta_c$, bulk $D_s^{\mathrm{phys}}$ is **strictly weak-link limited** ($\Delta D_s^{\mathrm{relax}}/D_s^{\mathrm{bare}} \to 1$); for $\eta_{\mathrm{ov}} > \eta_c$, overlapping puddles form filamentary high-current backbones that strongly raise $D_s^{\mathrm{phys}}$ above a weak background (Suite 6C), yet series weak-link bottlenecks still hold $D_s^{\mathrm{phys}}$ strictly below both $D_s^{\mathrm{bare}}$ and the equal-$\langle U_{\mathrm{eff}}\rangle$ homogeneous large-$N$ YSYK stiffness across both Harris random-mass (Model A) and random-Yukawa $g'(\mathbf{r})$ (Model B) ensembles (Suites 4A–4C).

## Contents

- [proof.md](proof.md) — Complete analytical derivations (Theorems 1–5), model equivalences, and full numerical verification tables.
- [verify_all.py](verify_all.py) — Standalone zero-dependency verification suite (Python 3 stdlib + auto-compiled C++17/OpenMP, 6 suites).
- [verification_output.txt](verification_output.txt) — Complete unedited stdout output from `verify_all.py`.
- [log.md](log.md) — Chronological literature review, derivations, and algorithmic log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory exported directly from the solver transcript.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums for all tracked artifacts.

## Reproduction

```bash
python3 verify_all.py --threads 8
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

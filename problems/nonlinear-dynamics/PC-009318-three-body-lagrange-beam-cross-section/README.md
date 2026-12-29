# PC-009318: Differential Cross Section of a Planar Three-Body Lagrange Beam

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** Physics Commons PC-009318 (`PC-9318`)  
**Result:** **Complete determination of the differential cross section $f(\omega)$ on $S^3$ for equal masses $m_1 = m_2 = m_3 = 1$, $G = 1$, $E = 1$** (with exact general scaling $f_{m,G,E}(\omega) = G^3 m^{15/2} E^{-3} f_{1,1,1}(\omega)$).

## Summary of Main Results

1. **Exact Undeflected Singularity ($\omega \to -s_-$):** In the orthonormal chiral tangent basis $(e_1, e_2, e_3)$ of $T_{-s_-} S^3$ (where $b_1 = L/\sqrt{2E}$), the large-$|b|$ eikonal map is globally invertible off three planes and yields the exact leading profile
   $$
   f\big(\cos\theta\,(-s_-) + \sin\theta\,\hat{u}\big) = \frac{108}{E^3\,\theta^6\,\big[(u_1 + 2u_3)(u_1 + \sqrt{3}\,u_2 - u_3)(u_1 - \sqrt{3}\,u_2 - u_3)\big]^2}\big(1 + O(\theta)\big),
   $$
   away from the three nodal great circles $\ell_k(\hat{u}) = 0$.
2. **Exact Single-Binary-Deflection Singularities ($\omega \to \mathcal{C}_{12}, \mathcal{C}_{23}, \mathcal{C}_{31}$):** Strong pairwise deflections trace three Euclidean circles $\mathcal{C}_{ij} \subset S^3$ of radius $1/\sqrt{2}$ (perimeter $\sqrt{2}\pi$). Incorporating the exact closed-form $O(1)$ pre-encounter tidal impact-parameter shift $\Delta d_0(\varphi)$ and evaluating the exact half-line Coulomb impulse $G(\varphi; \chi)$ gives the anisotropic leading law
   $$
   f\big(\omega_{12}(\chi) + \rho_\perp(\cos\alpha_\perp\hat{\nu}_1 + \sin\alpha_\perp\hat{\nu}_2)\big) \sim \frac{C_{12}(\chi, \alpha_\perp)}{2\sqrt{2}\,E\,\sin^2(\chi/2)\,\rho_\perp^4}, \qquad C_{12}(\chi, \alpha_\perp) = \sum_{\varphi \in \Theta_\chi^{-1}(\alpha_\perp)} \frac{|\Gamma_\chi(\varphi)|^4}{|\Gamma_\chi(\varphi) \times \Gamma_\chi'(\varphi)|},
   $$
   with multiplicity $N(\chi, \alpha_\perp) \in \{0, 1, 2, 3\}$, fold caustics pinching into $\mathcal{C}_{ij}$ on $[\chi_c^{(1)}, \pi - \chi_c^{(1)}]$ ($\chi_c^{(1)} = 0.931994\text{ rad}$, $\chi_c^{(2)} = 1.177170\text{ rad}$), and a nonempty **$N = 0$ shadow sector** (width $145.88^\circ$ at $\chi = \pi/2$) filled by a nonlinear second-order Rutherford boundary-layer singularity scaling as **$\rho_\perp^{-3}$**.
3. **Complete Classification of All Singular & Excluded Directions:**
   - Infinite-scale $m$-step sequential billiard hierarchy: $m = 0$ ($\theta^{-6}$ at $-s_-$), $m = 1$ ($\rho_\perp^{-4}$ bright / $\rho_\perp^{-3}$ shadow on $\mathcal{C}_{ij}$), $m = 2$ ($\delta_\perp^{-2}$ on six codimension-1 surfaces $\mathcal{S}_{ij\to jk}$), $m = 3$ ($\delta_\perp^{-1}$ logarithmic singularity on triple-binary surfaces for $\chi_1 \in (-2.5210, -0.6193)$), and $m \ge 4$ (finite).
   - Finite-$|b|$ codimension-1 fold caustics $\mathcal{K} = \Phi(\{\det D\Phi = 0\}) \subset S^3$ (integrable one-sided $\delta_\perp^{-1/2}$ singularities; $6.52\%$ reversed-orientation hyperbolic core volume inside $\|b\| \le 5$).
   - Excluded binary-collision circles $\Delta = \Delta_{12} \cup \Delta_{23} \cup \Delta_{31}$ (no density defined; intersected by $\mathcal{S}_{jk\to ki}$ and approached by capture boundaries).
   - Antipodal $+s_-$: the exact Lagrange-Kepler branch vanishes into triple collision as $f_{\mathrm{Lag}} \sim 2.0882\times 10^{-4}\,\theta_+^{2\sqrt{13}}$ ($2\sqrt{13} = 7.21110255$), while three exact $C_3$-symmetric zero-angular-momentum isosceles pre-images at $|b| = 0.10405974$ yield strictly positive $f(+s_-) \ge 6.08657 \times 10^{-5}$.
4. **Global Support & Verified Numerical Values:** Analytical open-set coverage plus a $42{,}000{,}000$ $D_3$-effective trajectory sweep with **0 / 4,800 empty $D_3$-fundamental voxels** ($28{,}800/28{,}800$ on full $S^3$) establishes $\operatorname{supp}(f) = S^3$. Multi-branch Newton-Jacobian values at 12 benchmark directions across $S^3$ are verified to $10^{-6}$ ($T_0$/tolerance convergence) and independently cross-validated against a $36{,}000{,}000$ $D_3$-effective stratified Monte Carlo pushforward.

## Reproduce

Run `python3 verify_all.py` (requires Python 3 and a C++17 compiler such as `g++` or `clang++`; OpenMP optional and auto-detected).

## Contents

- [proof.md](proof.md): Complete analytical derivations, theorems, singularity classification, and cross-validated numerical tables.
- [verify_all.py](verify_all.py): Self-contained 10-check verification suite (Python stdlib + embedded C++17/OpenMP regularized Levi-Civita + DOP853 engine).
- [verification_output.txt](verification_output.txt): Recorded verification output showing all checks passing.
- [log.md](log.md): Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted session trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files.

# Investigation & Verification Log — PC-003614

## Summary of Research Progression

1. **Literature Verification:** Downloaded and inspected the LaTeX source of the posing tutorial Miller & Monticone (`arXiv:2605.24738v2`, Sec. 4.3 "Scattering matrices: Changing the basis" & Secs. 1, 5), together with Guo & Fan (`arXiv:2408.05637` / PRB 110, 035430, 2024; PRL 130, 146202, 2023), Park et al. (`arXiv:2105.08954` / ACS Photonics 8, 2417–2424, 2021), Molesky et al. (`arXiv:1907.04418` / PRL 123, 257401, 2019; `arXiv:2001.11531` / PRR 2, 033172, 2020), Kuang, Zhang & Miller (`arXiv:2002.00521`), Kuang & Miller (`arXiv:2008.13325` / PRL 125, 263607, 2020), and Shim et al. (`arXiv:2112.10816`).
2. **Exact Generalized-Reciprocity Two-Scenario Framework & Material-Volume Ceilings (Proposition 1, Lemma 1, Theorem 1):**
   - Formulated $(a_i, e_i)$ simultaneously via $S_W(\chi)^T = S_W(\chi^{\mathcal{R}})$ with identical Green's operator $\Gamma_0$ and channel vector $\mathbf{v}_i$, deriving exact diagonal reciprocity $\langle \tilde{\mathbf{v}}_i | (\phi_1 - \phi_2) \rangle = 0$ and the universal 6-vector volume-eigenvalue bound $\rho_i \le \frac{k_0^3 V}{6\pi}$.
   - Proved the sharp single-channel ceiling $B(\eta_i) \le B(\frac{\zeta k_0^3 V}{6\pi})$ and multi-channel majorization/trace tightenings (Corollary 1.1).
3. **Exact Universal Nonreciprocity Envelope $\Delta_{\max}(\gamma)$ & Sharpness (Lemma 2, Theorem 2, Corollary 2.1):**
   - Proved $M(\chi)^\dagger M(\chi) = I + K(\chi)^\dagger K(\chi)$ and exact invariance $\gamma(\chi) = \gamma(\xi)$ for arbitrary $6 \times 6$ bianisotropic passive tensors ($\gamma \equiv \omega_c\tau$ for magnetized Drude plasmas).
   - Derived the strictly convex universal envelope $\sqrt{(1 - a_i)(1 - e_i)} + \sqrt{1 + \gamma_{\max}^2}\sqrt{a_i e_i} \ge 1$ and closed-form $\Delta_{\max}(\gamma_{\max})$, proving exact boundary saturation along the full curve by a subwavelength gyrotropic sphere.
4. **Time-Reversal Scaling Dichotomy & Cholesky-Certified 10-Variable Coupled Dual SDP (Theorems 3–4):**
   - Proved exact $O((k_0^3 V)^2)$ vs $O(k_0^3 V)$ dichotomy between self-time-reversed ($\tau_i = 1$) and circular ($\tau_i = 0$) channels.
   - Derived the reactive-power dielectric bound and 10-variable Cholesky-certified coupled dual SDP incorporating diagonal reciprocity, achieving $>1.5\times 10^5\times$ tightening on 19-voxel 3D dielectrics and $14.6\times$ tightening on self-TR plasmonic scatterers.

## Independent Audit & Replay

- Audited all references and locators directly against `refs/tex_2605.24738/tutorial.tex` and arXiv metadata: replaced three `.tex` line-number references (`Eq. (369)/(1546)/(1581)`) with exact section locators (`Sec. 1.3`, `Sec. 4.3`), corrected `PRL 123, 217401` $\to$ `PRL 123, 257401 (2019)` (`arXiv:1907.04418`), and normalized all remaining citations to verified opened metadata.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py`: all 5 verification suites passed with 0 violations across 500 random $6\times 6$ bianisotropic tensors, 50-digit `mpmath` certifications, 400 random 3D full-wave coupled-dipole scatterers, exact saturation witnesses (`1.67e-16` / `3.66e-15`), and 1,200 full-wave 19-voxel 3D binary structures.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.

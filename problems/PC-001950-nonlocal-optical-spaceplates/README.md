# PC-001950: Fundamental Performance Trade-Offs in Nonlocal Optical Spaceplates

**Claim:** **Full solution** deriving five conjecture-free, first-principles 3D Maxwell theorems (and six supporting lemmas) governing the jointly achievable compression ratio $R = d_{\mathrm{eff}}/d$, numerical aperture $\mathrm{NA}$, bandwidth $\Delta\omega$, thickness $d$, permittivity contrast $\Delta\varepsilon = \varepsilon_{\max} - 1$, minimum transmission $T_{\min}$, phase tolerance $\delta\phi$, polarization-mixing tolerance $\epsilon_{\mathrm{pol}}$, and higher-diffraction-order leakage $\epsilon_{\mathrm{diff}}$ for transversely patterned, multi-resonant passive dielectric metasurface spaceplates.

## Main Theorems

1. **Theorem 1 (Exact Light-Cone Causality, Semicircle Delay Floor, & Quasistatic Sum Rule — All Periods $\Lambda$, Arbitrary Loss/Dispersion):** Proves exact forward light-cone support $c\,t \ge \sqrt{|\Delta\mathbf{r}_\parallel|^2 + d^2}$ of the unit-cell-averaged 0th-order impulse response with zero unit-cell smearing, eliminates arbitrary common phase $\phi_0(\omega)$ via the Chebyshev semicircle weight $\sqrt{1 - x^2}$, and establishes the exact quasistatic polarizability sum rule and closed-form minimum-phase bandwidth bound $\bigl(\frac{\Delta\omega}{\omega_2}\bigr)^2(R - 1)(1 - \sqrt{1 - \mathrm{NA}^2}) \le 2\Delta\varepsilon$ (with explicit finite $(\delta\phi, T_{\min}, d/\lambda_2)$ terms).
2. **Theorem 2 (Exact Monochromatic $\Delta\omega = 0$ 3D Maxwell Bound for Subwavelength Multi-Resonant Metasurfaces):** Combines a $4\times 4$ unitary block-determinant identity, exact fixed-angle interference cancellation, and Courant–Fischer + Birman–Krein spectral-shift monotonicity to prove
   $$\frac{4 R d}{\lambda_0}\bigl(1 - \sqrt{1 - \mathrm{NA}^2}\bigr) - \frac{4\delta\phi + 2\arcsin(\epsilon_{\mathrm{pol}}/T_{\min})}{\pi} \;\le\; N_{\mathrm{tot},\,\varepsilon_{\max,\mathrm{slab}}}(\omega_0; \mathbf{0}, \Lambda),$$
   yielding a conjecture-free Maxwell proof of Miller's thickness limit (Corollary 2.1), exact onset of Bloch-folding enhancement above $a > \lambda_0/n_{\max}$ (Corollary 2.2), and the exact factor-of-2 dual-polarization penalty (Corollary 2.3).
3. **Theorem 3 (Exact Broadband $\Delta\omega > 0$ Maxwell–Pythagoras + Spectral-Shift Bounds):** Derives exact Bloch-Floquet Wigner–Smith and lateral-shift identities and proves the exact Maxwell–Pythagoras lower bound, strictly strengthening Shastri–Monticone (2022) for both TE and TM simultaneously while eliminating its unphysical divergence at $R\cdot\mathrm{NA} \le 1$ and generalizing rigorously to 2D/3D subwavelength multi-resonant metasurfaces.
4. **Theorem 4 (Complex-Frequency Volume-Operator Contrast Bound — Arbitrary Loss, Dispersion, & Period $\Lambda$):** Proves an explicit contrast/thickness bound at complex frequency $\tilde{\omega} = \omega_0 - i\gamma$, implying ultrathin/low-contrast bandwidth collapse $\Delta\omega/\omega_0 = O(k_0 d\,\chi_{\max}^2)$.
5. **Theorem 5 (Period-Independent Berezin–Li–Yau & Lippmann–Schwinger Bound — Arbitrary Superwavelength/Aperiodic $\Lambda \to \infty$ & Arbitrary $\epsilon_{\mathrm{diff}}$):** Proves
   $$\frac{\Delta\omega}{\omega_2}(1 - \mathrm{NA}^2)\bigl(1 - \sqrt{1 - \mathrm{NA}^2}\bigr)\overline{\Psi^2} \;\le\; \frac{(\varepsilon_{\max} - 1)^2}{\varepsilon_{\max}}\left[\frac{5\sqrt{15}}{108}n_{\max}^3(k_2 d)^2 + \frac{25\pi}{96}(n_{\max}^2 + 1)k_2 d\right],$$
   proving quantitatively that $(R - 1) \to 0$ as $\Delta\varepsilon \to 0$ and $\Delta\omega/\omega_2 \to 0$ as $k_2 d \to 0$ even for arbitrary superwavelength/aperiodic patterning and arbitrary diffraction orders.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof of Theorems 1–5, Lemmas 1–6, and Corollaries 2.1–2.3.
- [`verify_all.py`](verify_all.py): Independent 5-suite verification script (`SymPy`, 40-digit `mpmath`, exact TMM, full-wave 3D conical RCWA, 2D finite-box Maxwell diagonalization, coupled FP & GMR realizations, and 7 literature benchmarks).
- [`verification_output.txt`](verification_output.txt): Verbatim output of `python3 -B verify_all.py` (0 violations across all 5 suites).
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```

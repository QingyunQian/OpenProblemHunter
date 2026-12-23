# PC-001950: Partial Maxwell Performance Trade-Off Bounds for Nonlocal Optical Spaceplates

**Claim:** **Partial result** deriving five complementary first-principles 3D Maxwell upper/lower trade-off bounds (and supporting lemmas) within explicitly delimited regimes—combining minimum-phase causal sum rules (Theorem 1(c), applicable to 1D multilayer stacks rather than general patterned resonant metasurfaces with lower-half-plane transmission zeros), lossless subwavelength-periodic bounds (Theorems 2–3, $`\epsilon_{\mathrm{diff}} = 0`$, $`\epsilon_{\mathrm{pol}} < T_{\min}`$), a complex-frequency contrast bound (Theorem 4), and a period-independent Berezin–Li–Yau / Lippmann–Schwinger bound (Theorem 5, which reduces to the trivial ceiling $`\Delta\omega/\omega_0 \le 2.0000`$ in the ultrathin test regime of Suite 5.2)—together with a full $`L`$-averaged / Fejér finite-box spectral-shift proof for Lemma 3.4 and explicit comparison with Shastri–Monticone (2022). Tightness and constructive achievability of Theorems 1–5 remain open.

## Main Results and Scope

1. **Theorem 1 (Light-Cone Causality, Semicircle Delay Floor, & Minimum-Phase Sum Rule):** Proves exact forward light-cone support $`c\,t \ge \sqrt{|\Delta\mathbf{r}_\parallel|^2 + d^2}`$ of the unit-cell-averaged 0th-order impulse response with zero unit-cell smearing for all periods $\Lambda$ and lossy/dispersive media, eliminates arbitrary common phase $`\phi_0(\omega)`$ via the Chebyshev semicircle weight $\sqrt{1 - x^2}$, and establishes the quasistatic polarizability sum rule (Theorem 1(c), Eq. (2.7)). For **minimum-phase** spaceplates only (zero $`\mathbb{C}_-`$ transmission zeros—holding for 1D multilayers, **not** generically for patterned resonant metasurfaces), derives the closed-form bandwidth bound $`\bigl(\frac{\Delta\omega}{\omega_2}\bigr)^2(R - 1)(1 - \sqrt{1 - \mathrm{NA}^2}) \le 2\Delta\varepsilon`$ (Eqs. (2.8)–(2.9)).
2. **Theorem 2 (Monochromatic $\Delta\omega = 0$ 3D Maxwell Bound for Lossless Subwavelength-Periodic Metasurfaces):** Combines a $4\times 4$ unitary block-determinant identity, exact fixed-angle interference cancellation, and Courant–Fischer + $`L`$-averaged spectral-shift monotonicity (Lemma 3.4, proved via $`L`$-averaged finite-box eigenmode comparison and Fejér/Hellmann–Feynman eigenphase unwinding across multichannel open ports, evanescent orders, and BICs) to prove

   ```math
   \frac{4 R d}{\lambda_0}\bigl(1 - \sqrt{1 - \mathrm{NA}^2}\bigr) - \frac{4\delta\phi + 2\arcsin(\epsilon_{\mathrm{pol}}/T_{\min})}{\pi} \;\le\; N_{\mathrm{tot},\,\varepsilon_{\max,\mathrm{slab}}}(\omega_0; \mathbf{0}, \Lambda),
   ```

   yielding Miller's thickness limit (Corollary 2.1), onset of Bloch-folding enhancement above $`a > \lambda_0/n_{\max}`$ (Corollary 2.2), and the factor-of-2 dual-polarization penalty (Corollary 2.3).
3. **Theorem 3 (Broadband $`\Delta\omega > 0`$ Maxwell–Pythagoras + Spectral-Shift Bounds for Lossless Subwavelength Metasurfaces):** Derives exact Bloch-Floquet Wigner–Smith and lateral-shift identities and proves the Maxwell–Pythagoras lower bound, **complementary to Shastri–Monticone (2022) Eq. (3)**: Eq. (5.3) extends to both TE and TM, 2D/3D subwavelength metasurfaces, and explicit tolerances $`(T_{\min}, \delta\phi, \epsilon_{\mathrm{pol}})`$ while removing the $R\cdot\mathrm{NA}\le 1$ divergence and beating Shastri–Monticone at high index/thick stacks, whereas Shastri–Monticone Eq. (3) gives tighter numbers for moderate/low-index 1D TE stacks at moderate $`R\cdot\mathrm{NA} > 1`$ (e.g., on center-frequency $`\Delta\omega/\omega_c`$, $0.374$ vs $0.241$ at $`n_{\max}=1.5,\mathrm{NA}=0.5,R=5,d=5\lambda_2`$, and $0.461$ vs $0.318$ at $`n_{\max}=1.45,\mathrm{NA}=0.2,R=10,d=20\lambda_2`$).
4. **Theorem 4 (Complex-Frequency Volume-Operator Contrast Bound — Arbitrary Loss, Dispersion, & Period $`\Lambda`$):** Proves an explicit contrast/thickness bound at complex frequency $`\tilde{\omega} = \omega_0 - i\gamma`$, implying ultrathin/low-contrast bandwidth collapse $`\Delta\omega/\omega_0 = O(k_0 d\,\chi_{\max}^2)`$.
5. **Theorem 5 (Period-Independent Berezin–Li–Yau & Lippmann–Schwinger Bound — Lossless, Arbitrary $\Lambda \to \infty$, Arbitrary $`\epsilon_{\mathrm{diff}}`$):** Proves

   ```math
   \frac{\Delta\omega}{\omega_2}(1 - \mathrm{NA}^2)\bigl(1 - \sqrt{1 - \mathrm{NA}^2}\bigr)\overline{\Psi^2} \;\le\; \frac{(\varepsilon_{\max} - 1)^2}{\varepsilon_{\max}}\left[\frac{5\sqrt{15}}{108}n_{\max}^3(k_2 d)^2 + \frac{25\pi}{96}(n_{\max}^2 + 1)k_2 d\right].
   ```

   In bulk-to-moderate index/thickness regimes this forces $`(R - 1) \to 0`$ as $\Delta\varepsilon \to 0$, whereas in ultrathin low-contrast regimes where $`(k_2 d)^2\overline{\Psi^2}`$ is small relative to $`(\varepsilon_{\max}-1)^2/\varepsilon_{\max}`$, Eq. (7.4) reduces to the trivial physical ceiling $`\Delta\omega/\omega_0 = 2.0000`$ (as shown in `verification_output.txt` Suite 5.2). No tightness or achievability theorem is proved for Theorems 1–5.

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

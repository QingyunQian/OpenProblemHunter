# PC-005002: UV Consistency Bounds on Cosmological Galileon and Ghost-Condensate Backgrounds

This folder contains the complete proof and machine-verified Python 3 certification for OpenRSI Physics Commons problem **`PC-005002`** (*UV consistency bounds on cosmological Galileon and ghost-condensate backgrounds*).

- **Contributor:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))
- **License:** Text and data under **CC BY 4.0**; code under **Apache-2.0**.

---

## Headline Results

Without ever accessing a flat-space $\phi = 0$ Lorentz-invariant vacuum (and without assuming analyticity of boost-breaking Goldstone $`S`$-matrix amplitudes), we derive necessary UV consistency inequalities directly on rolling and FRW cosmological backgrounds using forward-tube Herglotz–Nevanlinna positivity, retarded shift-current $`\langle J^0 J^0\rangle_R`$ Leontovich dispersion relations, and curved-spacetime FRW / de Sitter Paley–Wiener microcausality:

1. **Ghost Condensate Branches & Cutoff Ceiling (Theorem 1A):** Excludes the NEC-violating branch $`P'(X_0) < 0`$ (on subhorizon modes $`k_{\mathrm{Jeans}}/a > H`$), superluminal $`P''(X_0) < 0`$ ($`c_s^2 > 1`$), and wrong-sign $`c_4 < 0`$. Proves the exact Herglotz–Nevanlinna momentum ceiling $`\Lambda_k^{\max} = \sqrt{\frac{1 - 4 c_s^2 + \sqrt{1 + 8 c_s^2}}{8\alpha}}`$ ($`\Lambda_k^{\max} = \frac{M^2}{2\bar M}`$ at $`c_s^2 = 0`$) and derives the exact non-vanishing microcausality integral $`I_{\mathrm{GC}}(k, \xi)`$ obstructing UV extrapolation above $k \sim \frac{M^2}{4\bar M}$.
2. **Gauged Ghost-Condensate $`\langle J^0 J^0\rangle_R`$ Dispersion Positivity (Theorem 1B):** Over exact $\mathbb{Q}$, all $`(a_4, b_4)`$ and 6-derivative operators except $`c_{6,6}`$ cancel identically from $\omega^2$ and $\omega^4$ of $`\tilde G_R^{00}(\omega, \omega\vec\xi)`$ at $`Z_x = P'(X_0) = 0`$, proving the convergent $`4`$D $\ell = 5$ lower bound $`\kappa_{E,t} - \kappa_{E,x}\xi^2 - c_{6,6}\xi^4 \ge \frac{(c_4\xi^3 - \frac{1}{2} c_c\xi)^2}{Z_t}`$ (at least $\frac{\bar M^4}{M^4}$ unitary, $\frac{4\bar M^4}{27 M^4}$ covariant), the $`3`$D/weakly coupled $`4`$D bound $`\kappa_E \ge \bar M^2`$, and the Stieltjes moment no-parametric-gap ceiling $`M_{\mathrm{UV}} \le \frac{M^2}{\bar M}`$. Contrasted directly with the UV-complete $`U(1)`$ complex scalar superfluid ($`c_{2n} > 0`$ for all $`n \ge 1`$).
3. **Exact de Sitter Hankel Mode & Paley–Wiener Bound (Theorem 1C):** Solves the exact de Sitter ghost-condensate mode equation via $`\sqrt{-\tau}\,H^{(1)}_{3/4}(\frac{1}{2}\sqrt{\alpha} H k^2 \tau^2)`$, proving order-$`2`$ entire growth in complex $k$ violates de Sitter Paley–Wiener microcausality whenever $`\frac{1}{2}(k_{\mathrm{phys}}(\tau_1) + k_{\mathrm{phys}}(\tau_2)) > \frac{M^2}{2\bar M}`$.
4. **100% Exclusion of the 4-Parameter Self-Accelerating Covariant Galileon Tracker (Theorem 2A):** Using exact all-redshift Horndeski perturbation theory, proves $`c_S^2(\epsilon) - 1 = \frac{2}{3}(\epsilon - 1) + \frac{2(3\epsilon + 1)}{3(2 - 3 w)} u \ge \frac{1 + \Omega_r}{3} > 0`$ at $`\Omega_{\mathrm{DE}} \ll 1`$, and establishes the exact all-redshift bound $`c_S^2 > 1`$ for all $`\Omega_{\mathrm{DE}} < \Omega_{\mathrm{DE}}^*(\Omega_r) = \frac{\sqrt{97 + 16\Omega_r} - 9}{8}`$ ($`\approx 0.106107`$ at $`\Omega_r = 0`$), ruling out `5403 / 5403` parameter-space points of the self-accelerating tracker.
5. **Off-Tracker Galileon Classification (Theorem 2B) & Gauged/Extended Bounds (Theorem 2C):** Excludes 100% of $`\mathcal{L}_5`$- and $`\mathcal{L}_4`$-dominated early ($`r_1 \ll 1`$) regimes via simultaneous $`Q_S > 0 \implies c_T^2 > 1`$, isolates the surviving late-approaching $`\mathcal{L}_3`$ cubic branch ($`\Omega_{\mathrm{DE}} > \Omega_{\mathrm{DE}}^*`$), proves the gauged cubic KGB $\ell = 3$ bound $`\kappa_E \ge \frac{g_3^2}{Z_t(1 - c_s^2)}`$, and certifies the Extended Galileon tracker sound speed $`c_S^2(p, q, \epsilon) = \frac{1 + (p + q - 1/2)\epsilon/q}{6 q}`$.

---

## Reproduction

`verify_all.py` uses **100% Python 3 standard library** (`fractions.Fraction`, `math`, `cmath`, `sys`, `time`) with no external dependencies:

```bash
python3 -IS verify_all.py
```

Expected result: `SUMMARY: 6/6 STAGES PASSED (0 FAILURES)` (verified on a Linux x86_64 compute node running Python 3.12.3; verbatim output recorded in `verification_output.txt`).

---

## Files

| File | Description |
| :--- | :--- |
| [`proof.md`](proof.md) | Complete mathematical derivation and branch-by-branch classification |
| [`verify_all.py`](verify_all.py) | Standalone 6-stage pure-Python-3-stdlib machine verifier |
| [`verification_output.txt`](verification_output.txt) | Verbatim certification output (`6/6 STAGES PASSED` in `3.42s`) |
| [`log.md`](log.md) | Concise chronological work log |
| [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) | Privacy-redacted session trajectory |

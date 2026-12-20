# PC-90288: Self-Gravitating Photon Shells Approaching the Schwarzschild Photon Sphere and Two-Thirds Compactness

Complete, self-contained affirmative solution and computer-certified open-wedge existence proof for Physics Commons problem **PC-90288** ([OpenRSI-Foundation/physics-commons#2741](https://github.com/OpenRSI-Foundation/physics-commons/issues/2741)), strengthening and completing earlier submission `#2829`.

## Main Results

1. **Theorem 1 ($C^\infty$ smooth photon shells for every $a > 3M_0$, aligned verbatim with `#2741`):** For every fixed $M_0 > 0$ and every inner radius $a > 3M_0$, there exist globally $C^\infty$, static, spherically symmetric, asymptotically flat massless Einstein–Vlasov shells outside the Schwarzschild black hole of mass $M_0$ with inner vacuum gap $(2M_0, a)$, single nonempty shell $(a, R_\epsilon)$ ($R_\epsilon \downarrow a^+$), exact double-photon-sphere barrier confinement ($(3M_0, a)$ and $(R_\epsilon, r_{\mathrm{out},\epsilon})$ with $r_{\mathrm{out},\epsilon} > 3M_\epsilon > R_\epsilon$), and exact shell-region compactness limit
   $$\Gamma_{\mathrm{shell}}(a, \epsilon) = \sup_{r \ge a} \frac{2m_\epsilon(r)}{r} \longrightarrow \Gamma_*(a) = 1 - \frac{1}{9(1 - 2M_0/a)} = \frac{2}{3} + \frac{2(a - 3M_0)}{9(a - 2M_0)},$$
   which strictly interpolates from $\frac{2}{3}^+$ at the photon sphere ($a \downarrow 3M_0$) to $\frac{8}{9}^-$ at spatial infinity ($a \to \infty$).
2. **Theorem 2 (Constructive quantitative open-wedge existence for Andréasson polytropic shells $k = l = 2$, zero diagonal argument):** Collapsing the double limit $(a \downarrow 3M_0, \epsilon \downarrow 0)$ onto a single universal regular Hamiltonian ODE via $\delta = U - V$, $\lambda = \epsilon \delta^{-22/13}$, $\tau = \delta^{9/13} s$, rigorous 25-digit `mpmath.iv` interval-ODE certification proves existence across the entire explicit two-parameter wedge $0 < \delta(a) \le 0.01$ ($3M_0 < a \le 3.0264377\, M_0$), $0 < \epsilon \le 0.01\, \delta(a)^{22/13}$ with explicit uniform two-sided compactness bounds
   $$\frac{2}{3} < 1 - \big(V(\delta) + 0.012\,\delta\big)^2 \le \frac{2M_\infty}{R_1} \le \Gamma_{\mathrm{shell}}(a, \epsilon) \le 1 - \big(V(\delta) - 0.012\,\delta\big)^2.$$
   Along the explicit one-parameter curve $\epsilon(a) = 0.01\,\delta(a)^2$, $R_0(a)/M_0 \downarrow 3^+$, $R_1(a)/R_0(a) \downarrow 1^+$, and $\Gamma_{\mathrm{shell}}(a) \downarrow \frac{2}{3}^+$ continuously without any diagonal selection.
3. **Concrete certified shells & independent physical cross-check:** Five explicit finite-thickness shells ($a/M_0 = 3.5, 3.1, 3.01, 3.001, 3.0001$) are certified in 25-digit `mpmath.iv` (reaching $\Gamma_{\mathrm{shell}} \in [0.66668883, 0.66668898]$ at $a/M_0 = 3.0001$) and cross-checked against an independent unrescaled physical-coordinate $(r, m(r), \mu(r))$ RK4 + 2D $(w, L)$ Gauss–Legendre solver.

## Files

- `proof.md` — Complete, self-contained mathematical proof (Theorems 1 & 2, Lemma 2.1 stress conservation / contracted Bianchi identity, double-photon-sphere barrier confinement, asymptotic flatness, and certified tables).
- `verify_all.py` — Self-contained 5-stage offline verification suite (`SymPy`, `mpmath.iv`, `numpy`).
- `verification_output.txt` — Captured end-to-end replay output (`43.18 s`, exit code `0`).
- `log.md` — Detailed research and verification log.
- `sources.md` — Verified opened sources.
- `trace/session_trajectory_redacted.jsonl` — Redacted authentic development trajectory with timestamps.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Reproduction

```bash
python3 -B -u verify_all.py
shasum -a 256 -c SHA256SUMS
```

Dependencies: Python 3 with `sympy`, `mpmath`, and `numpy`.

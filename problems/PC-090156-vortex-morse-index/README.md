# PC-90156: Unconditional Proof that the Real Morse Index of a Planar Ginzburg–Landau Vortex Never Exceeds $`n(n-1)`$

Complete, unconditional **`full solution`** to OpenRSI Physics Commons **PC-90156** ([Issue #1807](https://github.com/OpenRSI-Foundation/physics-commons/issues/1807)), settling the conjecture of del Pino, Liu, Musso, Wei, and Yang (`arXiv:2608.04976v1`, after Theorem 1.2):

$$
I_n \le n(n - 1) \qquad \text{for every integer } n \ge 1,
$$

and establishing the sharper strict inequality $`I_n < n(n - 1)`$ for every integer $n \ge 7$ (with $`I_1 = 0`$).

## Proof Architecture (Zero Conditional Inputs)

- **All $n \ge 1$ (Analytic)**: $`H^1`$-density of finite angular harmonics with radial $`C_c^\infty((0,\infty))`$ coefficients, orthogonal real-index additivity, profile monotonicity $`0 \le g \le f_n \implies \mathrm{ind}(Q_{n,m}) \le \mathrm{ind}(Q_{n,m,g})`$, exact ground-state factorizations for $m = 0$ and $m = 1$ (via an elementary 5-line Riccati blow-up proof that $`p(r) = \frac{n}{r}f_n - f_n' > 0`$ on $`(0,\infty)`$), and $`Q_{n,m} \ge Q_{n,1} \ge 0`$ for all $m \ge 2n - 1$. Immediately proves $`I_1 = 0`$ and reduces $n \ge 2$ to $`I_n = 2\sum_{m=2}^{2n-2}\mathrm{ind}(Q_{n,m})`$.
- **All $2 \le n \le 63$ (Rigorous 25-digit `mpmath.iv`)**: Piecewise-$`C^2`$ ratio maximum principle, explicit analytic tail subsolution $`g_{\mathrm{tail}}(s) = \sqrt{1 - e^{-2s} - 4n^{-2}e^{-4s}}`$ on $`[7/5,\infty)`$ (where both $`R_n[g_{\mathrm{tail}}] > 0`$ and $`V_{n,m} > 0`$ hold for all $`n \ge 2, m \ge 2`$), scalar square-completion reduction with reflection symmetry $`V_{n, 2n-m} \ge V_{n,m}`$, independent interval verification of quintic Hermite subsolutions, and exact piecewise-constant Prüfer angle propagation certifying $`I_n \le n(n-1)`$ ($`2 \le n \le 6`$) and $`I_n < n(n-1)`$ ($`7 \le n \le 63`$, min slack $2$ at $`n=7`$).
- **All $n \ge 64$ (Exact Rational/Integer + Filonov–Levitin–Polterovich–Sher Theorem 1.2)**: Independently audited and re-verified exact rational Bernstein barrier check, exact integer replay of $97{,}792$ blocks ($`1{,}359{,}614`$ intervals) for $64 \le n \le 319$ (min gap $82/5$ at $`n=64`$), and uniform exact rational ($`b = 1/28`$: $`I_n/n^2 + 1/n \le 0.986662 < 1`$) plus 40-digit `mpmath.iv` ($`b = 1/29`$: $`\le 0.968515 < 1`$) bounds for all $n \ge 320$.

## Contents

- `proof.md` — Complete, self-contained publication-grade proof covering every integer $n \ge 1$.
- `verify_all.py` — Standalone verification suite (SymPy + 25/40-digit `mpmath.iv` + exact rational/integer replay + negative controls; ~35s wall-clock, zero external data files).
- `verification_output.txt` — Clean stdout from `python3 verify_all.py` (exit code 0, assertions enabled).
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Quick Verification

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

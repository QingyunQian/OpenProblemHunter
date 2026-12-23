# PC-90138: Exact Structural Obstructions, Endpoint Asymptotics, Single-Excitation and Rank-≤3 Bounds, and Multi-Edge Equality Families

Complementary `partial result` submission for OpenRSI Physics Commons **PC-90138** ([Issue #1730](https://github.com/OpenRSI-Foundation/physics-commons/issues/1730)), explicitly building on and disjoint from [Submission #2011](https://github.com/OpenRSI-Foundation/physics-commons/issues/2011).

## Contents

- `proof.md` — Self-contained proofs of four non-overlapping theorems:
  - **Theorems 1A–1E**: Five exact structural no-go obstructions (row-wise bipartite concurrence/tangle failure $`K_2(\mathrm{Werner}(p)) > U_2(P)`$; SymPy-certified $2\mid 4$ complex Hadamard–Werner state $`|\Psi_{\mathrm{HW}}(p)\rangle`$ with $y = 12a^2 b^2$ strictly beating the $2\mid 2$ matched-pair maximum at identical $`\rho_A`$ spectrum for $`p > \frac{21+16\sqrt{6}}{73}`$; 25% single-row Werner monogamy deficit; failure of $`B`$-side projective measurement induction giving $`\frac{13+\sqrt{17}}{8} > 2`$; failure of Dong et al.'s Eq. (A10) 3/4-edge gap bound at $2\mid 3$ via an explicit shared-$`B_1`$ XY-exchange family reaching $`y \to 2`$).
  - **Theorem 2**: Direct $L = 0$ proof of $`y \le 2(1-P)`$ for all $2\mid 2$ pure states of Schmidt rank $\le 3$.
  - **Theorems 3A–3B**: Exact endpoint asymptotics $`U_m(1-\delta) = 2\delta + \frac{3(m-1)}{2m}\delta^2 + O(\delta^3)`$ and $`U_m(2^{-m}+\epsilon) = m - 2^m\epsilon + O(\epsilon^{3/2})`$ for all $m \ge 2$, plus the exact non-asymptotic bound $`y \le 2(1-P) \le 2m(1 - P^{1/m}) \le U_m(P)`$ for all $`A`$- or $`B`$-single-excitation pure states of arbitrary size $2 \le m \le n$.
  - **Theorem 4**: Explicit W-isometry disjoint-star equality family attaining $`y = U_m(P)`$ identically at every $`P \in [2^{-m}, 1]`$ with up to $n$ strictly positive edges for all $`2 \le m < n`$.
- `verify_all.py` — Standalone Python verification script (SymPy, NumPy, SciPy; zero external data files).
- `verification_output.txt` — Clean stdout captured from `python3 verify_all.py` (exit code 0).
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums of all published package files.

## Quick Verification

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

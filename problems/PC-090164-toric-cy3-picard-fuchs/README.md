# PC-90164: Cubic Picard–Fuchs Generators for Favorable Toric Calabi–Yau Threefolds

Major unconditional **`partial result`** for OpenRSI Physics Commons **PC-90164** ([Issue #1860](https://github.com/OpenRSI-Foundation/physics-commons/issues/1860), Conjecture 3 of S. Kotlewski & M. Stepniczka, `arXiv:2612.23426v1`).

## Main Theorems Proved

1. **Theorem 1 (Universal Euler–Jacobi Formula & Conifold Partial-Fractions Collapse)** — Closed-form critical-point representation of the Batyrev–Materov Yukawa cubic explaining structurally why $N_3 = n - 1$ arises from $d$-ray simplicial projections, matching all 16,608 favorable $n = 6$ reflexive polytopes (227/227 true positives, 0/16,381 false positives; zero counterexamples).
2. **Theorem 2 (Lorentzian Reality)** — Every canonical indecomposable summand $V_j(q)$ of $F(q)$ over $\mathbb{K}$ with $\dim V_j \ge 2$ is real (defined over the ordered Hahn–Puiseux field $\mathbb{K}_\mathbb{R}$).
3. **Theorem 3 (Unconditional Semisimplicity of $Z(Y)$, Elimination of $N_3 = n - 2$, and Full Proof for $n = 3$)** — Five-line sign obstruction on nilpotents + rank-3 monodromy matrix $M$ ($M^2 = 0$, $\dim\ker M^T = 2n-1$) contradicting monodromy irreducibility (`arXiv:2612.23426v1`, Lemma 2). Proves $\operatorname{rad}(Z(Y)) = 0$ and $N_3 \neq n - 2$ for all $n \ge 3$, and proves Conjecture 3 unconditionally for $n = 3$.
4. **Theorem 4 (Elimination of Constant Direct-Sum Splittings)** — Self-contained 4D Morse–Laplace proof of $\gamma_0 = \langle A^0, \delta_{\mathrm{van}}\rangle \neq 0$ along the positive-real principal conifold $\{M(a) = 1\}$, ruling out any constant real direct-sum splitting near LCS for all $n \ge 3$.
5. **Theorem 5 (Elimination of All Bounded Intermediate Splittings)** — Special-Kähler integrability ($F_4$) rules out any real indecomposable summand of dimension $d_2 \ge 3$ with bounded idempotent $v_m(e_2) = 0$ for all $n \ge 3$.
6. **Theorem 6 (Elimination of $(1, n - 1)$ Pole Splittings and Full Proof for $n = 4$)** — Reduced-echelon valuation analysis + eigenbasis $F_4$ contradiction rules out all $(1, n - 1)$ splittings even when $v_m(e_2) < 0$, proving Conjecture 3 unconditionally for $n = 4$ and isolating the single remaining open pole subcase at $n \ge 5$ ($d_1 \ge 2, d_2 \ge 3, v_m(e_2) < 0$).

## Contents

- `proof.md` — Complete, self-contained publication-grade proofs of Theorems 1–6 and exact characterization of the single remaining open subcase ($n \ge 5$).
- `verify_all.py` — Standalone verification script (7 symbolic + numerical suites, zero external data required, exit code 0).
- `verification_output.txt` — Clean stdout from `python3 verify_all.py`.
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Quick Verification

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

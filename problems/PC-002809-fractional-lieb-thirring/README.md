# PC-002809: Semiclassical Optimality, Non-Optimality Thresholds, and Critical Endpoints for Fractional and Polyharmonic Lieb–Thirring Constants

**Claim:** Major rigorous **partial result** on `PC-002809` (`PC-2809`) — six proved theorems sharply delineating the non-optimality phase diagram across $`(d, s, \gamma)`$, completely resolving Frank's critical-endpoint one-particle question negatively for every real $`s > 1`$ and $`d < 2s`$, establishing the universal $\gamma \ge 3$ constant-background perturbation barrier and universal finite-$`\gamma`$ Beckner–Hölder one-particle ceiling $`(2/e)^d < 1`$, and uncovering the exact Blaschke/Carleman/Benjamin–Ono integrable structure at $`(d, s) = (1, 1/2)`$. Global finiteness of $`\gamma_0(d, s)`$ for $s \ne 1$ (including Conjecture 1: $`\gamma_0(1, 1/2) = 2`$) remains open and is explicitly distinguished.

## Proved Theorems

1. **Theorem 1 (Lindhard–Kubo Criterion, Localization Lemma, Universal $\gamma \ge 3$ Barrier):** Self-contained periodic-to-$`\mathbb{R}^d`$ localization for all $`d \ge 1, s > 0, \gamma \ge 0`$; strict non-optimality criterion $`\Delta_{\gamma,d,s}(k) > 0 \implies L_{\gamma,d,s} > L^{\mathrm{cl}}_{\gamma,d,s}`$; and universal Hermite–Hadamard barrier proving $`\Delta_{\gamma,d,s}(k) < 0`$ for every $`d \ge 1, s > 0, k \ne 0`$, and $\gamma \ge 3$.
2. **Theorem 2 (Master Small-$`k`$ Formula, 1D Non-Analytic Cusp, and $`\gamma_0(1, s) \ge 3`$):** Exact closed-form $`C_2(\gamma, d, s)`$ for all $`4s + d > 2`$ and $`\gamma > 0`$ via a distributional third-derivative $`\mu`$-shift identity; exact 1D cusp $`C_{\mathrm{cusp}}(\gamma, s) k^{1+4s}`$ ($`0 < s < 1/4`$) and log cusp ($`s = 1/4`$) for $`\gamma \in (2, 3)`$, proving $`L_{\gamma, 1, s} > L^{\mathrm{cl}}_{\gamma, 1, s}`$ for all $`\gamma < \min(3, 1 + 1/(2s))`$ — in particular **$`\gamma_0(1, s) \ge 3`$ for every $`0 < s \le 1/4`$**.
3. **Theorem 3 ($`2 k_F`$ Kohn Anomaly in $d = 1, 2, 3$ and Conformal-Sphere CLR Excess):** Exact 1D Kohn roots $`\gamma_{\mathrm{Kohn}}(1, 1/2) = 1 + 1/\sqrt{2}`$ and $`\gamma_{\mathrm{Kohn}}(1, 1) = 3/2`$; for polyharmonic $`s > 1`$, $`\gamma_{\mathrm{Kohn}}(1, s)`$ beats both $`1 + 1/(2s)`$ and $`\gamma_1(1, s)`$; in **$`d = 2`$**, a 3-line elementary inequality proves $`\Delta_{1,2,s}(2) > 0`$ for all $`s \in [1/2, 1)`$, establishing **$`L_{\gamma, 2, s} > L^{\mathrm{cl}}_{\gamma, 2, s}`$ strictly above $`\gamma = 1`$** (verified across $`0 < s < 1`$ and by 2D Bloch diagonalization); in $d = 3$, $`\gamma_{\mathrm{Kohn}}(3, s) > 1/2`$ for $s \ne 1$; and at $\gamma = 0$ ($`d > 2s`$), conformal stereographic potentials prove $`L_{0, d, s} > L^{\mathrm{cl}}_{0, d, s}`$ universally.
4. **Theorem 4 (Complete Negative Resolution of Frank's Endpoint Question for All Real $`s > 1, d < 2s`$):** At $`\gamma = 1 - d/(2s) > 0`$, $`L^{(1)}_{1-d/(2s), d, s} = G_1(0) = \frac{2s}{2s-d} L^{\mathrm{cl}}_{1-d/(2s), d, s}`$, and for every real $`s > \max(1, d/2)`$ (including $`s \in (1, 3/2)`$ in $d = 1$, answering Frank `arXiv:2007.09326` §5.3), an explicit two-delta configuration proves $`L_{1-d/(2s), d, s} \ge L^{(2)}_{1-d/(2s), d, s} > L^{(1)}_{1-d/(2s), d, s}`$.
5. **Theorem 5 (1D Half-Laplacian $`(d, s) = (1, 1/2)`$ & Chiral Benjamin–Ono Lax Operator):** (a) Exact sharp $`L^{(1)}_{2, 1, 1/2} = L^{\mathrm{cl}}_{2, 1, 1/2} = \frac{1}{3\pi}`$ (5-line Carleman proof, unique optimizer $`V_1(x) = \frac{2}{1+x^2}`$); (b) exact Blaschke decoupling, zero-diagonal heat-trace identities, and Laguerre–Whittaker proof that $`V_N(x) = \frac{2N}{1+x^2}`$ achieves exact semiclassical equality at $\gamma = 1$ and $\gamma = 2$ for every $N \in \mathbb{N}$; (c) exact sharp semiclassical Lieb–Thirring inequality for the chiral / Benjamin–Ono Lax operator $`L_V = \Pi_+(-i\partial_x - V)\Pi_+`$ on $`H_+^2(\mathbb{R})`$ for all $\gamma \ge 1$.
6. **Theorem 6 (Finite-$`\gamma`$ Beckner–Hölder One-Particle Ceiling & $s \to \infty$ Exactness):** Explicit universal ceiling $`L^{(1)}_{\gamma,d,s}/L^{\mathrm{cl}}_{\gamma,d,s} \le \frac{p}{\gamma}\!\left(\frac{2p(p-1)^{(p-1)/2}}{(p+1)^{(p+1)/2}}\right)^d \to (2/e)^d < 1`$, plus exact bandlimited $s \to \infty$ semiclassical optimality for all $\gamma \ge 1, d \ge 1$.

## Contents

- [`proof.md`](proof.md): Complete, self-contained mathematical proof of Theorems 1–6 and statement of open Conjecture 1.
- [`verify_all.py`](verify_all.py): Independent verification suite (`SymPy`, 40-digit `mpmath`, direct 1D/2D Bloch diagonalization, Petviashvili solver, Laguerre–Whittaker roots, random Blaschke spectra, Malmquist–Takenaka Hessian, Toeplitz checks).
- [`verification_output.txt`](verification_output.txt): Verbatim output of `python3 -B verify_all.py` (**105 PASSED, 0 FAILED**).
- [`log.md`](log.md): Investigation, discovery, and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```

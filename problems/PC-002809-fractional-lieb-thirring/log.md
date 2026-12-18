# Investigation & Verification Log — PC-002809

## Problem
- **ID:** `PC-002809` (`PC-2809`)
- **Title:** Semiclassical optimality of fractional and polyharmonic Lieb–Thirring constants for large $\gamma$
- **Scope of Contribution:** Rigorous major partial resolution (Theorems 1–6), clearly separating proved theorems from the remaining open global question (including Conjecture 1: $\gamma_0(1, 1/2) = 2$).

## Discovery & Verification Timeline

1. **Literature Inspection (2026-12-18):**
   - Opened and inspected the primary arXiv sources: `arXiv:2007.09326` (Frank 2020, §5.3), `arXiv:2403.04347` (Corso–Ried 2024), `arXiv:2610.21716` (Chen–Yang 2026), `arXiv:2212.03139` (Gérard 2022), and `arXiv:2308.07829` (Gérard–Topalov 2023).

2. **Lindhard–Kubo Framework, Localization, and $\gamma \ge 3$ Barrier (Theorems 1–3):**
   - Proved periodic-to-$\mathbb{R}^d$ localization from scratch for all $d \ge 1, s > 0, \gamma \ge 0$ via translation-averaged Hilbert–Schmidt commutator estimates.
   - Derived the 10-line unitary variational proof of the Lindhard–Kubo criterion for all $\gamma \ge 1$ (including exact Bragg resonance $|k| = 2$), disjoint-ball Feshbach–Grushin for $0 < \gamma < 1, |k| > 2$, and transverse-momentum reduction for $0 < \gamma < 1, d \ge 2, 0 < |k| < 2$.
   - Discovered the universal $\gamma \ge 3$ Hermite–Hadamard barrier proving $\Delta_{\gamma, d, s}(k) < 0$ for all $d \ge 1, s > 0, k \ne 0, \gamma \ge 3$.
   - Proved the master small-$k$ formula $C_2(\gamma, d, s)$ for all $4s + d > 2, \gamma > 0$ via the distributional third-derivative $\mu$-shift identity, and discovered the non-analytic 1D origin cusp ($0 < s < 1/4$) and critical log cusp ($s = 1/4$) with Peano trapezoidal boundary-layer cancellation, proving $\gamma_0(1, s) \ge 3$ for all $0 < s \le 1/4$.
   - Analyzed the $2k_F$ Kohn anomaly across $d = 1, 2, 3$: proved $\gamma_{\mathrm{Kohn}}(1, s)$ strictly exceeds both $1 + 1/(2s)$ and $\gamma_1(1, s)$ for polyharmonic $s > 1$, proved analytically in 3 lines that $\Delta_{1, 2, s}(2) > 0$ for all $s \in [1/2, 1)$ (giving $L_{\gamma, 2, s} > L^{\mathrm{cl}}_{\gamma, 2, s}$ strictly above $\gamma = 1$, confirmed by direct 2D Bloch diagonalization), verified $\gamma_{\mathrm{Kohn}}(3, s) > 1/2$ for $s \ne 1$, and proved universal CLR excess at $\gamma = 0$ ($d > 2s$) via conformal stereographic potentials.

3. **Endpoint Resolution, $(1, 1/2)$ Blaschke Structure, and Large-$\gamma$ Ceiling (Theorems 4–6):**
   - Resolved Frank's endpoint question (`arXiv:2007.09326` §5.3) negatively for all real $s > \max(1, d/2)$ via $-\Delta_\xi \hat{G}_1(0) = 0$ and a constructive two-delta Birman–Schwinger family, extending Förster–Östensson (2008) to all real $s > 1$ (including $s \in (1, 3/2)$ in $d = 1$) and all dimensions $d < 2s$.
   - Proved for $(d, s) = (1, 1/2)$: exact $L^{(1)}_{2,1,1/2} = \frac{1}{3\pi}$ via Carleman's inequality; exact Blaschke decoupling, zero-diagonal heat-trace identities, and Laguerre–Whittaker proof of exact semiclassical equality on all $V_N(x) = \frac{2N}{1+x^2}$ at $\gamma = 1, 2$; and exact sharp semiclassical Lieb–Thirring inequality for the chiral / Benjamin–Ono Lax operator $L_V$ for all $\gamma \ge 1$.
   - Derived the explicit finite-$\gamma$ Beckner–Hölder ceiling $L^{(1)}_{\gamma,d,s}/L^{\mathrm{cl}}_{\gamma,d,s} \le \frac{p}{\gamma}(2p(p-1)^{(p-1)/2}/(p+1)^{(p+1)/2})^d \to (2/e)^d < 1$ and $s \to \infty$ bandlimited exactness.

4. **Independent Coordinator Audit (2026-12-18):**
   - Verified every derivation, sign, constant (including Carleman constant $1/(4\pi)$, unitary commutator signs, Peano remainder, Duhamel $m=2$ coefficient $-t^3/(24\pi)$, and chiral Lax infinite-product trace cancellation) and fixed two citation-locator mismatches against the opened `.tex` sources (`arXiv:2007.09326` §5.3 instead of §4.3; `arXiv:2308.07829` §2 following Theorem 2.2 instead of source line numbers).
   - Re-ran the staged `verify_all.py` cleanly (**105 PASSED, 0 FAILED**), generated `SHA256SUMS`, and passed zero-leak audit with 0 hits.

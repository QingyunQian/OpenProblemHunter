# Research Log — PC-90963 (Floating Elastic Strip Guided Wave)

- **Problem:** Physics Commons **PC-90963** (GitHub issue #8626: *Can widening a floating elastic strip switch off an antisymmetric guided wave?*)
- **Date:** 26 December 2026 (UTC)
- **Result:** **NO** — global persistence proved across the entire parameter range $p > 0$, $0 < \nu \le 1/2$, $0 < \eta < 1$, and all $0 < a_1 < a_2$, together with the sharp universal detuning bound $\eta < 4(3 - 2\sqrt{2})\nu^4 \le (3 - 2\sqrt{2})/4 \approx 0.0428932$.

## Chronological Discovery & Audit Summary

1. **Problem intake and proposer repository audit (14:17–14:18 UTC):**
   - Read the problem statement verbatim and inspected the proposers' pinned repository (`DelicateNorman/ice-strip@2195ca46b6c7ba6ada233d38b46ed7774d8d4cfe`), including `proof.md`, `compare.py`, `modal.py`, `box.py`, `algebra.py`, `verify.py`, `audit.py`, and `log.md`.
   - Opened and verified Crossref metadata and accepted manuscripts for Porter (2018, DOI `10.1093/qjmam/hby014`) and Zeng et al. (2021, DOI `10.1017/jfm.2021.335`).
   - Observed that $S(a; p, \nu, \eta) = \nu \tilde{S}(a; \gamma, \eta)$ ($\gamma = 1/p$) is linear in $\nu$ with $\tilde{S}$ independent of $\nu$, reducing any loss counterexample to finding $\tilde{S}(a_1) > 2$ and $\tilde{S}(a_2) < \tilde{S}(a_1)$ for some $a_1 < a_2$.

2. **Two-pronged global numerical exploration (14:18–14:23 UTC):**
   - Ran a 1,890-point global $(\gamma, \eta)$ scan across $\gamma \in \{0\} \cup [10^{-5}, 10^5]$ and $\eta \in [10^{-7}, 0.249]$ on dense widths $a \in [0.2, 5000] \cup \{\infty\}$: **zero** loss candidates with $\tilde{S}(a_1) > 2$ and $\tilde{S}(a_2) < \tilde{S}(a_1)$; all dips occurred at small $a < 1.3$ with $\tilde{S} < 1$.
   - Ran a 2,500-point adaptive scan resolving both the slow decay scale $1/\operatorname{Re}(r_{\min})$ and oscillation scale $\pi/\operatorname{Im}(r)$ across $\gamma \in \{0\} \cup [10^{-6}, 10^6]$ and $\eta \in [10^{-8}, 0.2499]$: **zero** overshoots above $\tilde{S}_\infty$ and **zero** dips at $a \ge 6$ above machine roundoff ($10^{-15}$).
   - Computed exact analytical derivatives $\partial_a \tilde{S}(a)$ and exact leading asymptotic coefficients $K_1$ of $\tilde{S}(a) - \tilde{S}_\infty \sim K_1 e^{-2 r_{\min} a}$ across 1,260 $(\gamma, \eta)$ pairs ($\eta$ up to $0.99$): in **100%** of pairs, $r_{\min}$ was real, $K_1 < 0$, and $\partial_a \tilde{S}(a) > 0$ for all $a \ge 2$ and all points with $\tilde{S}(a) \ge 1$. Pivoted decisively to proving global persistence (`NO`).

3. **Breakthrough — Noether Spatial Hamiltonian Identity (14:23–14:27 UTC):**
   - Formulated the rational-approximation ODE system $Y_{m,-}$ in edge-fixed coordinates $\xi = a - x$ where all center boundary conditions are homogeneous Neumann ($y'(0) = 0$) and all edge boundary conditions are fixed.
   - Derived the exact Hadamard / Noether width-derivative identity at criticality $S_{m,-}(a_0) = 1$:
     $$\frac{2(eg)(Jg)}{\tilde{S}_{m,-}(a_0)^2}\tilde{S}_{m,-}'(a_0) = \mathcal{H} = -\mathbf{w}(0)^T (J A)\mathbf{w}(0),$$
     where $J = \operatorname{diag}(1, -1, \dots, -1)$, $JA = (JA)^T$, and $\mathbf{w}(x) = \mathbf{y}(x) - t\mathbf{y}_*$ eliminates the linear forcing identically. Verified to 8 digits numerically (`ratio = 1.00000000`) and later to $> 25$ digits in 100-digit arithmetic.
   - Identified why the proposers' dilation approach failed at $\eta > 0$: evaluating $\mathcal{H}$ at the edge $x = a$ yields $1 - \eta(Jg)^2 - \gamma u'(a)^2 - 2(1-\nu)g(a)^2$ (which cancels $O(1)$ terms down to $O(e^{-2 r_1 a})$), whereas evaluating $\mathcal{H}$ at the center $x = 0$ removes the cancellation completely.

4. **Sharp detuning bound and $J$-orthogonal slow/fast splitting (14:27–14:35 UTC):**
   - Proved the sharp universal detuning bound $\eta + 2(1-\nu)\sqrt{\eta} < \nu^2$ ($\eta < 4(3 - 2\sqrt{2})\nu^4 \le (3 - 2\sqrt{2})/4 \approx 0.0428932$) in 3 lines by completing the square $\int_0^a (w'' - s w' + \sqrt{\eta}w)^2\,dx \ge 0$ with $s = \sqrt{2 + 2\sqrt{\eta}}$.
   - Proved the exact kernel sum identities $\sum_{j=1}^{m/2} c_j / L_j^2 = 1/2$ and $\sum_{j=1}^{m/2} c_j / (L_j^2 - 1) = 1$ for every even $m \ge 2$, yielding the exact sum-of-squares coercivity $\mathbf{w}^T \operatorname{Sym}(A)\mathbf{w} \ge 2g^2 + \tilde{u}^2 + \|\tilde{z}\|^2$.
   - Split $\mathbf{w}(x) = \alpha(x)\mathbf{v}_1 + \mathbf{w}_{\rm fast}(x)$ $J$-orthogonally onto the single slow real eigenmode $\mu_1 = r_1^2 \in (0, 0.022)$ ($r_1 < 0.1484$), giving $\mathcal{H} = H_{\rm slow} + H_{\rm fast}$ with zero cross term.
   - Proved $\tilde{v}_f^2 \le \frac{1}{150}\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f$ on $\mathbf{v}_1^\perp$ by Cauchy–Schwarz, giving $\mathbf{w}_f^T \operatorname{Sym}(A)\mathbf{w}_f \ge 0.996^2 \|\mathbf{w}_f\|_2^2$ uniformly in $m, \gamma, \eta$, and maximum-principle decay $\|\mathbf{w}_{\rm fast}(0)\|_2 \le \|\mathbf{w}_{\rm fast}(a)\|_2 / \cosh(0.996 a)$ via $r_\varepsilon = \sqrt{\|\mathbf{w}_{\rm fast}\|_2^2 + \varepsilon^2}$.

5. **Global closure and verification (14:35–14:46 UTC):**
   - Derived elementary 3-line Gram matrix bounds for $C_{22}$ and $C_{11}$ (no parabolic bump or $2 \times 2$ matrix algebra needed), yielding $a > 1.59/\nu^2 \ge 6.36$ globally and $a > 0.148\gamma/\nu^2 \ge 0.592\gamma$ for $\gamma > 15$.
   - Closed the proof in two elementary cases: $-H_{\rm fast}/H_{\rm slow} < 0.111 < 1$ for $0 < \gamma \le 15$ and $< 0.0015 < 1$ for $\gamma > 15$.
   - Audited all symbolic identities (SymPy), certified all constants in 80-digit interval arithmetic (`mpmath.iv`), verified the Noether identity to $< 10^{-50}$ relative error and slow/fast attenuation in 280-digit arithmetic (down to $10^{-253} < 3.5 \times 10^{-245}$ at $a = 565$ via eigenvalue-free Denman–Beavers matrix square root and decaying matrix exponential), and cross-checked against an independent direct nonlocal DST-IV displacement discretization.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9207#issuecomment-8106848868). Whole problem

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.

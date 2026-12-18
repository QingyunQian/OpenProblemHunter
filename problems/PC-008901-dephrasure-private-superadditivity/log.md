# Investigation & Verification Log — PC-008901

## Problem
- **ID:** `PC-008901` (`PC-8901`)
- **Title:** Superadditivity of private information for identical dephrasure channels
- **Question:** For fixed $0 < p, q < 1/2$ and independent uses of the memoryless qubit dephrasure channel $\mathcal{N}_{p,q}$, is there any parameter pair $(p, q)$ and finite $n \ge 2$ for which $I_p(\mathcal{N}_{p,q}^{\otimes n}) > n\,I_p(\mathcal{N}_{p,q})$?

## Discovery Timeline

1. **Literature Inspection (2026-12-18):**
   - Opened and inspected the source papers on arXiv: `arXiv:1806.08327v3` (Leditzky–Leung–Smith 2018, PRL 121, 160501), `arXiv:2507.16920v2` (Wu–Ma–Fullwood 2025), `arXiv:2508.09978v1` (Bhalerao–Leditzky 2025), `arXiv:2011.05949v4` (Hirche–Rouzé–Stilck França 2022), `arXiv:2202.11688v1` (Hirche–Leditzky 2022), and checked arXiv entries for `quant-ph/0304127v6`, `quant-ph/0607018v2`, and `2003.00583v2`.
   - Identified the exact structural obstacle noted by Leditzky–Leung–Smith (2018): proving strict superadditivity of $I_p$ requires (a) rigorously proving the exact single-letter upper bound $I_p(\mathcal{N}_{p,q})$ rather than relying on numerical heuristics, and (b) exhibiting an explicit $n \ge 2$ ensemble that provably beats $n\,I_p(\mathcal{N}_{p,q})$.

2. **Exact Single-Letter Formula (Theorem 1):**
   - Exploited Pauli covariance of both $\mathcal{N}_{p,q}$ and $\mathcal{N}_{p,q}^c$ to establish $I_p(\mathcal{N}_{p,q}^{\otimes n}) \ge n\Delta_1(I_2/2) + I_c(\sigma, (\mathcal{N}_{p,q}^c)^{\otimes n})$ via uniform Pauli twirling.
   - Proved analytically on the full region $\mathcal{R}_2 = \{0 < q \le j(p)\}$ that $\max_\rho \Delta_1(\rho) = \Delta_1(I_2/2)$ (via strict log-convexity of $g(t) = \operatorname{artanh}(\sqrt{t})/\sqrt{t}$ and strict monotonicity of $h(u) = (1-u)g'(u)/g(u)$ via an exact positive hyperbolic power series) and $\max_\rho(-\Delta_1(\rho)) = \phi(r^*)$ (via strict concavity of $F(u) = h_2((1+\sqrt{u})/2)$), completely resolving the Leditzky–Leung–Smith single-letter conjecture on $\mathcal{R}_2$.
   - This reduces two-letter private-information superadditivity on $\mathcal{R}_2$ directly to complementary coherent-information superadditivity: $I_c(\sigma, (\mathcal{N}_{p,q}^c)^{\otimes 2}) > 2\,I_c(\mathcal{N}_{p,q}^c)$.

3. **Explicit Two-Letter Discovery & Analytical Mechanism (Theorems 2 & 3):**
   - Numerical exploration of rank-2 two-qubit mixed states revealed that mixing an entangled superposition $|\psi_1(\theta)\rangle = \cos\theta|\Phi^-\rangle + \sin\theta|\Psi^-\rangle$ ($\theta > \pi/4$) with a small weight $\varepsilon$ of $|\Phi^+\rangle$ boosts the single-erasure kernel overlap $a_{E,01}(\theta) = \frac{4p(1-p)\sin^2\theta}{1 - (1-2p)^2\sin^2(2\theta)}$ with $a'(\pi/4) = 1 > 0$.
   - Computing the exact matrix-logarithm expansion of the no-erasure blocks yielded the closed-form asymptotic exponent derivative $\partial_\theta K(p, \theta)|_{\theta=\pi/4} = -2s[(1+s^2)\operatorname{artanh}(s) - s] < 0$ for every $s = 1 - 2p \in (0, 1)$, proving purely analytically that two-letter superadditivity holds for *every* $p \in (0, 1/2)$ and all sufficiently small $q > 0$, with $I_c((\mathcal{N}_{p,q}^c)^{\otimes 2}) / (2 I_c(\mathcal{N}_{p,q}^c)) \to +\infty$ as $q \to 0^+$.
   - Extracted clean rational witness $(p, q) = (1/8, 1/8)$, $(a, b) = (9, 10)$, $\varepsilon = 1/15000$, along with three additional small-$q$ rational witnesses reaching a $1.7769\times$ complementary coherent-information ratio.

4. **Independent Audit & End-to-End Interval Upgrade:**
   - Audited every lemma, sign, matrix decomposition, remainder uniformity in $q$, and citation against the opened source `.tex` files and arXiv metadata; corrected a minor sign shorthand in the prose for $\operatorname{Tr}_2(\rho_0)$ vs $\operatorname{Tr}_1(\rho_0)$ and explicitly added SymPy verification of $B_{00}(\rho_0), B_{00}(\rho_1), \operatorname{Tr}_2(\rho_0), \operatorname{Tr}_1(\rho_0)$.
   - Upgraded `verify_all.py` so that all Kraus constructions, all 16 Pauli-twirled states, and all Ostrowski/Weyl residual norms ($\delta, \eta$) are computed strictly in 80-digit directed-rounding `mpmath.iv` interval arithmetic with zero heuristic margins, passing completely in `13.72s` alongside an independent 2D Bloch-disk interval branch-and-bound upper bound and an independent NumPy/SciPy float64 cross-check.

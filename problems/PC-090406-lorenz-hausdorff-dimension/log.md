# Research and Verification Log — PC-90406

## 1. Problem Analysis & Mathematical Strategy
- **Target**: Classical Lorenz attractor $\Lambda$ ($\sigma = 10, \rho = 28, \beta = 8/3$, Tucker 2002). Required explicit rational bounds $L \le \dim_H(\Lambda) \le U$ with airtight proof.
- **Overcoming Leonov's 2.40131 barrier**: Pointwise singular-value bounds $\sigma_1 \sigma_2^\theta$ blow up near the singularity curve $\Gamma = W^s_{\mathrm{loc}}(0) \cap \Sigma$ for $\theta < 0.40131$. By replacing pointwise singular values with a macro-bin strip-thickness potential (using exact Liouville determinant $\det DR = \frac{f_z(x)}{f_z(R(x))} e^{-(41/3)T}$ and tracking the singular strip $S \setminus \Gamma$ into its finite tip with contraction $\mu_{\max}(S) \le 7.29 \times 10^{-12}$), the 2.40131 barrier disappears completely.
- **Tightening to Milestone 4 (width $< 0.01$)**: Forward $k$-step pieces spread across ~50 micro-cells and inflate $\mu_{\max}/\mu_{\min}$ by ~3x. Pulling macro-bins **backward** $k = 8$ steps shrinks every preimage tube to 1–3 micro-cells wide at every step, reducing the upper/lower gap to $0.0046 < 0.01$ while automatically enforcing 100% pairwise distinct itineraries in $\{0, 1\}^8$ for the lower bound.

## 2. Key Technical Developments & Audit Fixes
1. **Exact dyadic symmetry-folded coordinates**: $U = (17x + 47y)/64$, $V = (y - x)/4$ align $\Gamma$ nearly vertically ($|dU_\Gamma/dV| < 0.0022$) and fold $\mathcal{N} = \mathcal{N}^- \cup \mathcal{N}^+$ onto a single degree-12 dyadic polynomial band $\mathcal{N}^-$.
2. **Exact flow-quotiented tangent propagation (`TanVec::step_quot`)**: Subtracting $\alpha_n f(\mathbf{x}_n)$ with scalar $\alpha_n$ at each integration step preserves tangent congruence modulo $\mathbb{R} f(\mathbf{x})$ (annihilated identically by Poincaré projection onto $\Sigma$), cutting near-$\Gamma$ tangent wrapping by ~100x.
3. **Self-audit hardening (7 upgrades applied before final certification)**:
   - Made all domain, cylinder, and polydisc constants exact dyadic rationals (`U_MIN = -121/16`, `U_MAX = 235/32`, `H_V = 3/256`, `r_u = 13/128`, `r_v = 3/256`, `r_w = 7/2`, `r_wm = 1/32`, `rho_v = 1/32`, `rho_w = 21/4`, `Ss = 1/64`, `rho_u = 1/4`, `Au = 1/8192`, `Bu = 1/128`).
   - Replaced floating-point `fact` in `iv_exp_small` with outward-rounded interval factorial (since $20! > 2^{53}$).
   - Replaced unsigned `rough_enclosure_W(yc_t, dt_iv.mag())` at all 3 section-crossing projections with signed `rough_enclosure_W_iv(yc_t, dt_iv)` enclosing $H = \operatorname{hull}(0, \delta t_{\mathrm{iv}})$.
   - Added step-by-step `yr[2]` phase automaton certifying exact first downward returns (no skipped loops).
   - Explicitly checked Banach contraction Lipschitz constants $L_s < 1$, $(L_{u,1}, L_{u,2}) < 1$, the $k=0, j \ge 3$ term in $|\psi| \le S_s \max(q_v q_w, q_v^3)$, and `phiw_2 = 2 B_u / rho_u^2`.
   - Proved backward $C^s$-invariance on $S \setminus \Gamma$ via 2D diagonal dominance of the $\delta\xi = 0$ direction (`(-21.28, -2.49) < 0`, giving $DF^{-1}(C^s) \subset [-0.00185, 0.00333] \subset\subset C^s$).
   - Upgraded Cert 5 to pure horizontal $C^u$-curve expansion $\lambda_U = \inf |dU|$ (eliminating any stable-foliation assumption), certified $C^s$-boundary clearance `(0.0371, 0.0676) > 0.0351`, certified self-covering base cell `r_self = 437`, certified bounded-step backward return to `[-6.5, 6.5]`, and proved Lemma 5.1 via the exact telescoping wedge identity (zero end-triangle error).
   - Explicitly emitted **both** singular halves $S_L$ and $S_R$ (2 edges from `m_sing` per hit) in Cert 6 and used the certified `U(p+)` enclosure from Cert 2 (no hardcoded tip constant).

## 3. Final Dual-Engine Verification Result
- Ran `python3 verify_all.py` (Stage 1: C++17 with `-O2 -ffp-contract=off -fno-fast-math -fopenmp`, 37.2 s; Stage 2: completely independent pure-Python `math.nextafter` engine re-verifying Certs 1, 2, 3 [28 stratified micro-cells], 5, 6, 7, 100.1 s).
- **Result**: `20605/10000 <= dim_H(Lambda) <= 20651/10000` (`[2.0605, 2.0651]`, width `0.0046 < 0.01`), `ALL CHECKS PASSED`.

Review revision. Section 2.2 now uses the full raw three-dimensional variation with a terminal condition on the chosen comparison line. The previous fixed-$\delta\xi$ argument is withdrawn. Cert 2 checks backward invariance with outward margin above 0.309, the preimage slopes in $[-0.001498,0.002979]$, and a small seed box with certified exits. Section 4 supplies separate upper and lower inclusions for Tucker's attractor without asserting full-flow transitivity of a folded model. Section 5 now controls the supremum of a product along actual orbit segments and accounts for incomplete end blocks. Both verification stages were rerun. The verification output covers the numerical inequalities, while the analytic deductions require mathematical review.

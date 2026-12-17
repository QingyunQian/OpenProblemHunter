# Chronological Investigation Log (PC-90136)

## 1. Problem Ingestion & Literature Audit
- Retrieved Physics Commons Problem **PC-90136** (GitHub Issue #1698) and the proposer's pinned calibration materials (`DelicateNorman/pc-open-questions-20261216`, commit `aecc98c7a198d32ae9295ce0a0db89fa6c24df94`). Verified no prior solution issues existed for PC-90136.
- Downloaded and read Lonati & Riccobelli (`arXiv:2612.24194v1`, Dec 2026) in full, including Theorem 2.1, Remarks 1–6, Table 1, and Appendices A–B (mixed-coordinate global injectivity and $C^\infty$ regularization).
- Downloaded and inspected Conti (`arXiv:2612.14730v1`, Dec 2026), confirming that the proposer's qualitative upper bound $\lambda_c < 1$ via Friesecke–James–Müller geometric rigidity (Theorem 3.1) yields no explicit constant.
- Identified the two open quantitative gaps:
  1. The strongest *rigorous* lower bound was Biot's infinitesimal wrinkling threshold $\sqrt{s} \approx 0.543689$ ($s^3+s^2+3s-1=0$), while Lonati & Riccobelli's Table 1 reported an *uncertified* numerical transition between $\lambda = 0.640$ (negative) and $\lambda = 0.641$ (positive).
  2. Zero explicit quantitative upper bound $\lambda_c \le U < 1$ existed.

## 2. Track A — Generalized Multi-Harmonic Crease Exploration
- Analyzed why Lonati & Riccobelli's injective trial stalled at $\lambda = 0.640$:
  1. Their transition-zone profile $q(t, \vartheta)$ was restricted to a single even harmonic $c_2(t)\cos(2\vartheta)$.
  2. Their parametrization locked the reference-state stretch $\lambda_0$ to the target stretch $\lambda$, constraining the geometry of the transition annulus.
- Observed three structural improvements preserving exact $\det D\phi \equiv 1$ and the global injectivity proof of Appendix A verbatim:
  1. Extending $q(t, \vartheta)$ to a full cosine Fourier expansion $\sum_{k=0}^K c_k(t)\cos(k\vartheta)$ (including $k=0$ radial dilation and odd modes $k=1,3,5,\dots$ capturing up–down crease asymmetry). Note that $H(t, \pi)$ depends only on $\beta$ and $c_0$, so the free-boundary enclosure $H(t, \pi) > \pi/2$ stays purely radial.
  2. Parametrizing the dimensionless crease-tip velocity $v(t) = d'(t)/R(t) = 64 u^3(1-u)^3 P_v(2u-1)$ directly (eliminating $e^T$ ill-conditioning and guaranteeing exact $C^3$ interface matching at $t=0$ and $t=T$).
  3. Uncoupling the reference boundary stretch $\lambda_0$ from the target stretch $\lambda$ via the exact isochoric affine rescaling $\tilde\phi = F_\lambda F_{\lambda_0}^{-1} \phi$, so that the effective stretch $\lambda_{\mathrm{eff}} = \lambda_0 (-E_2/E_1)^{1/4}$ can be maximized directly.
- **Failed early optimizer attempts and fixes**:
  - SciPy L-BFGS-B with finite-difference gradients failed due to $10^{-6}$ bisection noise in $\vartheta_b(t)$ corrupting $10^{-8}$ finite differences. Fixed by implementing exact automatic differentiation (`jax`, 64-bit) with safeguarded Newton + implicit differentiation for $\vartheta_b(t)$, verified against central finite differences to $10^{-9}$.
  - Non-smooth max-hinge and steep quartic penalties triggered L-BFGS-B `ABNORMAL` line-search terminations. Fixed by switching to smooth un-normalized quadratic hinge penalties enforcing strict positive margins on $q$, $\partial_\vartheta H$, and $H(t, \pi) - \pi/2$.
- **Numerical discovery (uncertified)**: With modes $k=0,\dots,10$ ($N=18$, $\kappa=1.9999$), optimization achieved $\lambda_{\mathrm{eff}} \approx 0.647298$ (with $\min q \approx 0.180$, $\min \partial_\vartheta H \approx 0.289$, $\min(H(t,\pi)-\pi/2) \approx 4.23 \times 10^{-5}$, independently checked by Cartesian finite differences to $|\det D\tilde\phi - 1| < 10^{-8}$). This strongly indicates the true crease threshold exceeds $0.647$, far above Lonati & Riccobelli's $0.640$–$0.641$ transition.

## 3. Track A — Rigorous Interval Certification (`mpmath.iv`)
- Constructed a compact, well-conditioned rational candidate (`cand_T6.5`: modes $k=0,\dots,6$, polynomial degree $N=10$, $\kappa = 999/500 = 1.998$, $T = 13/2 = 6.5$, all remaining coefficients rounded to exact rationals $p/10^5$) with wide positivity margins ($\min q > 0.26$, $\min \partial_\vartheta H > 0.25$, $\min(H(t,\pi)-\pi/2) > 9 \times 10^{-4}$) and $\lambda_{\mathrm{eff}} \approx 0.646778$.
- **Engineering obstacles overcome during interval certification**:
  1. *Monomial-basis Wilkinson blowup*: Expanding Chebyshev polynomials into monomial powers $u^k$ created $10^9$ alternating coefficients and catastrophic precision loss. Fixed by evaluating Chebyshev polynomials directly as centered Taylor jets around each chunk midpoint $u_m$.
  2. *Implicit-curve derivative blowup*: Reparametrizing $\vartheta = s\,\vartheta_b(u)$ caused $\vartheta_b^{(4)}(u)$ to reach $10^{11}$. Eliminated completely by splitting each $u$-chunk into a fixed-$\vartheta$ rectangle $[u_a, u_b]\times[0, \vartheta_{\mathrm{base}}]$ (integrated via Boole's rule in $u$ and Simpson's rule in $\vartheta$ with zero $\vartheta_b$-derivatives) plus an adaptive staircase boundary strip using an $O(h^3)$ linear-cancellation area enclosure.
  3. *Base-state cancellation swell*: Evaluating $|\nabla\phi_1|^2 - \lambda_0^2$ directly on interval boxes suffered $O(e^{2T}) \sim 10^6$ cancellation near $u=1$. Eliminated by pulling back via $F_{\lambda_0}^{-1}$, subtracting the exact zero-integral divergence term $2\lambda_0(1-\lambda_\star^4)(\partial_{X_1}\phi_1 - \lambda_0)$, and exploiting right-orthogonal invariance of $D\psi - I = Q(\varphi)[(I+G)R(\delta H) - I]Q(\varphi)^T$ to reduce the integrand to $\lambda_0^2[(dU_R - dV_T)^2 + (dV_R + dU_T)^2 - (1-\lambda_\star^4)(p_1^2+p_2^2)]$. Together with $\lambda_0^4\cos^2\vartheta + \sin^2\vartheta = \frac{1+\lambda_0^4}{2} - \frac{1-\lambda_0^4}{2}\cos(2\vartheta)$, this reduced interval remainder widths by more than $300\times$.
  4. *Code audits caught and fixed before final run*: (i) fixed boundary-strip peel threshold so zero thin slices can ever be skipped; (ii) added explicit Moore–Krawczyk assertions in `enclose_thb_range`; (iii) fixed odd-index loop bound in Taylor-jet squaring `j_sq` caught immediately by our Block 2 exact $C^3$ interface check, and added explicit Taylor-jet self-consistency assertions to Block 1.
- Simplified the $C^\infty$ regularization proof compared to Lonati & Riccobelli's Appendix B: because $[CERT\ 1]$ proves $H(t, \pi) - \pi/2 \ge 9.04 \times 10^{-4} > 0$ strictly on $[0, T]$ and all profile perturbations vanish to order 3 at $t=0, T$, direct smooth cutoff $\beta_\delta, v_\delta, c_{k,\delta}$ converges in $C^2([0, T])$ without requiring $b_\delta \ge 0$ or solving an auxiliary integral equation, preserving all strict inequalities and negativity of excess energy for sufficiently small $\delta, \varepsilon > 0$.

## 4. Track B — First Explicit Quantitative Upper Bound
- Developed an elementary, self-contained 2D complex-analysis proof bounding the full non-injective supremum $\lambda_{\mathrm{ov}} \ge \lambda_c$ strictly below $1$, avoiding Whitney coverings, Lipschitz truncation, Korn's inequality, and existential rigidity constants:
  1. Using Wirtinger derivatives $g = \partial f, h = \bar\partial f$ ($f = u_1 + i u_2$), derived exact pointwise identities $|1+g|^2 = 1 + |h|^2$ and $A - B = 4\|h\|_{L^2(H)}^2$.
  2. Applied the Beurling–Ahlfors $L^2$-isometry to $h\mathbf{1}_H$ and Bergman projection onto $A^2(H) = \mathcal{O}(H^\circ)\cap L^2(H)$ to decompose $g = F + g_\perp$ with $\|g_\perp\| \le \|h\|$ and $\|\,|1+F|-1\,\|_{L^2(H)} \le 2\|h\|$.
  3. Proved an explicit quantitative **Disk Lemma** on $\mathbb{D}$ using Green's identity with $\eta(\rho) = (1-\rho^2)^2$ ($\Delta\eta = 16\rho^2 - 8$), splitting into large-$\varepsilon$ and small-$\varepsilon$ regimes via the exact trigonometric identity $|a_0 + w| - a_0 - \operatorname{Re} w = \operatorname{Im} w \tan(\theta/2)$ and zero-mean projection $P_\perp$ on $B_r$.
  4. Integrated over all disks $B(z_0, \gamma|y_0|) \subset H$ via exact horizontal Plancherel (producing the Catalan generating function $\alpha(\gamma r) = \frac{2(1-\sqrt{1-\gamma^2 r^2})}{\gamma^2 r^2} - 1$) and exact Fubini weight $W_\gamma = \frac{2(1-\sqrt{1-\gamma^2})}{\gamma^2}$.
  5. Chose double-Pythagorean rationals $\gamma = 24/25$, $r = 5/8$, $\varepsilon_0 = 37/500$, yielding exact rational geometry constants $W_{24/25} = 25/16$, $\alpha(3/5) = 1/9$, $\sqrt{W_\gamma/\alpha(\gamma r)} = 15/4$, and certified at 50-digit `mpmath.iv` precision that $K \le 16.54166$, $A/(A-B) \le 290.6758$, and $\lambda_c \le \lambda_{\mathrm{ov}} \le 0.999139 < 1$.

## 5. Final Verification Status
- Executed `python3 -I verify_all.py` (exit code 0, total wall time `232.28s`), captured verbatim in `verification_output.txt`:
  - Block 1 (SymPy identities + Taylor-jet consistency): PASS (`1.77s`).
  - Block 2 (exact $C^3$ interface checks + 30-digit Cartesian FD checks): PASS (`max |det(D phi) - 1| = 1.090e-17`, direct vs zero-cancellation rel err `5.925e-12`, `0.47s`).
  - Block 3 (`[CERT 1]`): $\min_{t\in[0,T]}(H(t,\pi)-\pi/2) \ge 9.041980 \times 10^{-4} > 0$ (`4.84s`).
  - Block 4 (`[CERT 2]`): $\min q \ge 0.262375 > 0$, $\min \partial_\vartheta H \ge 0.252265 > 0$ (`412 boxes`, `3.65s`).
  - Block 5 (`[CERT 3]`): $E_{\mathrm{tot}}(1293/2000) \in [-0.06243003, -0.02881297] < 0$ (`total width = 3.3617e-02`, `221.53s`), rigorously certifying $\lambda_c > 0.6465$.
  - Block 6 (`[CERT 4]`): $K \le 16.54165950$, $A/(A-B) \le 290.67571341$, certifying $\lambda_c \le \lambda_{\mathrm{ov}} \le 0.9991388232 < 0.999139 < 1$ (`0.01s`).

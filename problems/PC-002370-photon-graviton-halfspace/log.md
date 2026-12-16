# Research Log — PC-002370

**Problem**: Infrared-finite half-space positivity bounds on photon-graviton EFT couplings and charged-black-hole extremality (`PC-002370`).  
**Contributor**: Qingyun Qian (`https://github.com/QingyunQian`).

This log records the complete derivation path, false starts, obstructions discovered along the way, and the final certified breakthroughs.

---

## 1. Exact 4D Einstein–Maxwell EFT Tensor Check & Bulk EM Duality

- Starting from the mostly-plus `(-,+,+,+)` Einstein–Maxwell EFT Lagrangian
  $$\mathcal{L} = \sqrt{-g}\left(\frac{M_{\mathrm{Pl}}^2}{2}R - \frac{1}{4}F_{ab}F^{ab} + \alpha_1(F_{ab}F^{ab})^2 + \alpha_2(F_{ab}\tilde{F}^{ab})^2 + \beta W_{abcd}F^{ab}F^{cd}\right)$$
  with $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$, we contracted the full 4D minimal stress-tensor vertex $V_{\min}^{\mu\nu}$, the Weyl vertex $V_\beta^{\mu\nu}$ (including exact Riemann, Ricci, and scalar-curvature trace subtractions), and the de Donder graviton propagator directly on exact rational Pythagorean kinematics ($\cos\theta = 3/5$, $\sin\theta = 4/5$) in 160-bit interval arithmetic.
- Verified all 6 flat-space channels (`++--`, `++++`, `+++-`, `xx->xx`, `yy->yy`, `xy->xy`) against Henriksson–McPeak–Russo–Vichi (`arXiv:2203.08164`, JHEP 06 (2022) 158) to `< 10^{-35}`:
  - `xx->xx`: $\alpha_1 \to 8(s^2+t^2+u^2)$, $\alpha_2 \to 0$, $\beta/M_{\mathrm{Pl}}^2 \to +2(s^2+t^2+u^2)$, $\beta^2/M_{\mathrm{Pl}}^2 \to +10stu$.
  - `yy->yy`: $\alpha_1 \to 8(s^2+t^2+u^2)$, $\alpha_2 \to 0$, $\beta/M_{\mathrm{Pl}}^2 \to -2(s^2+t^2+u^2)$, $\beta^2/M_{\mathrm{Pl}}^2 \to +10stu$.
  - `xy->xy`: $\alpha_1 \to -8t^2$, $\alpha_2 \to 8(s^2+u^2)$, $\beta/M_{\mathrm{Pl}}^2 \to 0$, $\beta^2/M_{\mathrm{Pl}}^2 \to -4stu + \frac{2}{3}t^3$.
- Verified exact bulk electromagnetic duality $F_{ab} \mapsto \tilde{F}_{ab}$ leaves $(F^2)^2$ and $(F\tilde{F})^2$ invariant while strictly negating $W_{abcd}F^{ab}F^{cd} \mapsto -W_{abcd}F^{ab}F^{cd}$ (error $< 10^{-43}$).

## 2. DD-Strip Graviton Decomposition & Discovery of the Nonlocal Weyl Operator

- Implementing Ziyu Dong's (`arXiv:2610.19149v2`, Eq. 4.15) exact Dirichlet/Neumann projector decomposition $\mathcal{P} = \mathcal{P}_D + \mathcal{P}_N$ on the flat strip $y \in [0, Y_0]$ with reflecting walls, we performed a full first-principles normal-mode sum over both Dirichlet ($n \ge 1$) and Neumann ($n \ge 0$, including the massless $n=0$ zero mode $1/(q^2 Y_0)$) graviton sectors.
- **Discovery 1 (Exact Neumann Decoupling)**: The entire Neumann sector—including the IR-divergent massless zero mode $n=0$—decouples identically at $O(s_\parallel^2)$ from all three photon polarization channels (`TE+TE`, `TM+TM`, `TM+TE`), for both minimal gravity and the $\beta WFF$ vertex (algebraic check `(p_1 p_1) P_N (p_2 p_2) = 0`, numerical mode sum $\sim 10^{-13}$).
- **Discovery 2 (Nonlocal Weyl Formula)**: On the DD strip, the $O(s_\parallel^2)$ coefficient of the $\beta WFF$ exchange is **not** local like in flat space; instead, integrating $\partial_y^2 G_{\mathrm{DD}}$ by parts against the Dirichlet graviton modes yields
  $$\mathcal{M}_\beta^{\mathrm{TE+TE}}(q) = +4\frac{\beta}{M_{\mathrm{Pl}}^2}s_\parallel^2\Big(2q^2\langle\rho_{\mathrm{TE}}, G_{\mathrm{DD}}(q)\rho_{\mathrm{TE}}\rangle - \langle\rho_{\mathrm{TE}}, \rho_{\mathrm{TE}}\rangle\Big),$$
  with the opposite sign for `TM+TM` and identically zero for `TM+TE`. Its effective coupling ratio $\eta_\beta(q) = \frac{2q^2\langle\rho, G_{\mathrm{DD}}(q)\rho\rangle - \langle\rho,\rho\rangle}{\langle\rho,\rho\rangle} \in (-1, +1)$ approaches $-1$ for $q \ll k_g$ and $+1$ for $q \gg k_g$ (recovering flat-space `xx->xx` vs `yy->yy`).
- Also derived and numerically verified the exact double-Weyl $\beta^2/M_{\mathrm{Pl}}^2$ coefficients on the DD strip:
  - `TE+TE` (`TM+TM`): $+\frac{\beta^2}{M_{\mathrm{Pl}}^2} s_\parallel^2\big[4\sum c_n^2 \frac{(q^2-k_n^2)^2}{q^2+k_n^2} + 6q^2\langle\rho,\rho\rangle + 6\langle\rho',\rho'\rangle\big]$,
  - `TM+TE`: $-4\frac{\beta^2}{M_{\mathrm{Pl}}^2} s_\parallel^2 \sum P_{\mathrm{TM}}(n)P_{\mathrm{TE}}(n)\frac{(q^2-k_n^2)^2}{q^2+k_n^2}$ (purely $t$-channel; $s$- and $u$-channel contributions vanish identically at $O(s_\parallel^2)$).

## 3. Obstruction & Dead Ends Eliminated

1. **Dead End 1 — Radial $\mathbb{R}^4$-PSD kernels cannot match the electric/magnetic WGC ratio $\bar{\eta}_\beta = -1$**:
   - Initially we attempted to use Dong's $\mathbb{R}^4$ cubic kernel $(1-r/q_{\max})_+^3$ to directly bound $4\alpha_1 - \beta/M_{\mathrm{Pl}}^2$. Because $q \sim q_{\max} \gg k_1$, $\eta_\beta(q)$ was mostly positive ($\bar{\eta}_\beta \approx +0.02$), failing to hit the $-1$ ratio needed for $4\alpha_1 - \beta/M_{\mathrm{Pl}}^2$ on `TE+TE`!
   - We proved this is a structural theorem: by Bochner's theorem, for *any* radial PSD kernel on $\mathbb{R}^d$ with $d \ge 3$, its 1D marginal $\hat{w}_1(\xi) = \int_{\mathbb{R}^{d-1}} \hat{w}_d(\sqrt{\xi^2+|\mathbf{k}_\perp|^2})\,d^{d-1}k_\perp$ is monotonically non-increasing in $|\xi|$. For $d = 4$, $\hat{w}_1(\xi) = 4\pi \int_{|\xi|}^\infty \hat{w}_4(K) K\sqrt{K^2-\xi^2}\,dK$, which forces $\int_0^\infty w(q) \eta_\beta(q)\,dq > -\int_0^\infty w(q)\,dq$, i.e. $\bar{\eta}_\beta > -1$ strictly!
   - **Breakthrough**: Passing to the single-mode equal-mass $\mathbb{R}^2$ sector ($d \equiv 0$, $r = q$) unlocks the $\mathbb{R}^2$-PSD Bessel modulation $J_0(\alpha q)$, whose Fourier transform on $S^1$ is $[J_\ell(\alpha P)]^2 \ge 0$ (by Jacobi–Anger / Graf addition) yet whose 1D profile oscillates negatively in $q$. A convex combination $(1-\lambda)J_0(\alpha_- q) + \lambda J_0(\alpha_+ q)$ achieves **exact $\bar{\eta}_\beta = -1$** (zero gap on $\beta/M_{\mathrm{Pl}}^2$) and $\langle q^2 \rangle < 0$ simultaneously, and linear programming over multi-frequency mixtures confirmed the single-frequency root is globally optimal over the full Bessel cone.

2. **Dead End 2 — Naive 2-mode `TM{0,2}` on `E-wall` for Magnetic WGC**:
   - On the electric conducting wall (`E-wall`: $A_a|_{0,Y_0}=0$, $\partial_y A_y|_{0,Y_0}=0$), individual `TM` modes behave as $\cos(n\pi y/Y_0) \ne 0$ at the walls. Cancelling the wall amplitude via $v_0 - c v_2$ works for contact terms at $d=0$, but smearing across unequal masses $d = ((k_1^2-k_3^2)^2+(k_2^2-k_4^2)^2)/\Lambda^2 > 0$ suppresses the off-diagonal $(0,2)$ term relative to diagonal $(0,0)$ and $(2,2)$, breaking the wall cancellation (`wall_frac` jumped to $1.4 \times 10^{-2}$).
   - **Breakthrough**: Because bulk Einstein–Maxwell EFT enjoys exact electromagnetic duality $F \mapsto \tilde{F}$, placing the theory on the exact EM-dual magnetic conducting strip (`M-wall`: $\tilde{A}_a|_{0,Y_0}=0$, $\partial_y \tilde{A}_y|_{0,Y_0}=0$, i.e. $F_{ay}|_{0,Y_0}=0$) swaps `TE` $\leftrightarrow$ `TM` and flips $\beta \mapsto -\beta$ while keeping $\alpha_1, \alpha_2, M_{\mathrm{Pl}}$ and all Dirichlet graviton modes identical. Single-mode `TM_1 + TM_1` on `M-wall` vanishes at the walls as $\sin(\pi y/Y_0)$ ($O((Y_0\Lambda)^{-5})$ wall fraction!) and gives the exact Magnetic WGC bound $4\alpha_1 + \beta/M_{\mathrm{Pl}}^2$ with $c_{\mathrm{mag}} = c_{\mathrm{elec}}$.

3. **Dead End 3 — Keeping $J_0(\alpha q)$ inside the polarization-IBP factor**:
   - Putting $J_0(\alpha q)$ inside Factor A before applying 3-step integration by parts inflated the tail threshold $X_0$ from $\sim 20$ to $> 426$ because $(d/du)^3 J_0(\alpha q_{\max} u) \sim (\alpha q_{\max})^3$.
   - **Breakthrough**: By the discrete convolution / Schur product theorem on $S^1$, factoring $J_0(\alpha q)$ outside as its own scalar $\mathbb{R}^2$-PSD factor completely decouples $\alpha$ from the polarization determinant proof: $\mathbf{K}_{\mathrm{full}}(\theta) = \frac{J_0(\alpha q)}{s_\parallel - 4m^2} [K_{A0}\,\mathbf{M}_{\mathrm{reg}}] \otimes [K_B\,\mathbf{M}_{\mathrm{reg}}]$. This certifies positivity simultaneously for **all $\alpha \ge 0$**, **all $\ell \in \mathbb{Z}$**, **all $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$**, and **all $Y_0\Lambda_{\mathrm{EFT}} \ge 9.82$** with $X_0 = 16$ (Factor B) and $X_0 = 24$ (Factor A0).

## 4. Standing-Wave Crossing Check & Numerical Certification Fixes

- **Standing-wave gauge projection**: Verified that the single universal meromorphic standing-wave pair
  $$A_{\zeta,i}^\mu = \tilde{\zeta}_i^\mu \sqrt{2}\sin(k_i y)\,e^{i p_{i\parallel}\cdot x_\parallel}, \qquad A_{\eta,i}^\mu = \left[\hat{y}^\mu\sqrt{2}\cos(k_i y) - i\frac{k_i}{p_{i\parallel}\cdot Q_i}Q_i^\mu\sqrt{2}\sin(k_i y)\right] e^{i p_{i\parallel}\cdot x_\parallel}$$
  satisfies exact `E-wall` boundary conditions and exact Lorenz gauge $\partial_\mu A^\mu = 0$ on all four legs simultaneously, swaps legs $1 \leftrightarrow 3$ identically under $s_\parallel \leftrightarrow u_\parallel$ crossing, and produces a real symmetric partial-wave kernel unitarily equivalent (via $U = \mathrm{diag}(i, 1)$) to the traveling-wave matrix.
- **Interval certification refinements in `verify_all.py`**:
  - Replaced naive midpoint quadrature in Stage 5B with exact Filon–Taylor quadrature on $[0, 4]$ and exact $x^2$-scaled 2-step IBP on $[4, X_0]$, paired with adaptive $(z, \mu)$ cell refinement in the steep corner $(z \to 1, \mu \to 0.32)$ and memoized trig weights.
  - Eliminated interval dependency inflation in the convex bracket $\lambda = N_1/(N_1 - N_2)$ via exact Möbius monotonicity enclosure $\mathrm{hull}(f(\lambda_{\mathrm{lo}}), f(\lambda_{\mathrm{hi}}))$, tightening all Electric/Magnetic bounds to $\sim 0.1\text{–}0.3\%$ interval width.
  - Caught that $\rho_{\mathrm{TM}}(0) \ne 0$ makes $\sum P_{\mathrm{TM}}(n)^2 k_n^2 = \infty$ while the cross sum $\sum |P_{\mathrm{TM}}(n) P_{\mathrm{TE}}(n)| k_n^2$ converges as $O(1/n^2)$, replacing the naive Parseval gradient bound with an exact closed-form $1/n^2$ analytical tail bound.
  - Replaced fixed uniform quadrature with adaptive panel subdivision near $q = 0$ (plus exact closed form $q_{\max}/4$ for $d=0$) to resolve the sharp $1/(q^2 + k_1^2)$ graviton peak at large $Y_0$ (up to $Y_0 = 375$) and the delicate wall-layer cancellation in 2-mode dyonic packets.

## Revision for the review of #1342

This entry supersedes the early numerical counts and unqualified EFT claims. The earlier record and redacted trajectory describe the original analysis.

- Corrected the extra division by x squared in the two-step IBP determinant and diagonal, then ran the full six-stage verifier again. The compact minima round to 7.743e-3 (65 cells and 2,194 boxes) and 3.628e-4 (166 cells and 8,397 boxes).
- Added residuals to the master inequalities and separated leading local matching from derivative and wall corrections. Used a symmetric fixed-transfer contour to exclude direct and crossed heavy poles. Derived a two-polarization tensor bound with an explicit summable tail for the reference diagrams. Checked the scalar inequalities in kk_bound.py and stored the upper bounds in kk_output.txt.
- Restricted optimization claims to the reported finite family. The single-mode PSD result is distinct from the exploratory two-mode grid. Tables round the retained coefficient intervals outwards.
- OpenAI Codex assisted with the revisions, literature checks, code and reruns.

# Research Log — PC-90989

**Problem:** Physics Commons PC-90989 (Issue #8885), *"Where does a long confined elastic wire store a fractional turn?"*, posed by Xinglang Zhang and Zhiqing Cui (`DelicateNorman/wire-phase`, commit `38a237a2d66cb5a2ab35e7f50c8611733930e724`).

**Outcome:** **PROVED.** For every $n \ge 1$ and $d \in [0, 2\pi]$, $e_n(d) \ge \min\{e_1(d), 2(2\pi - d)\}$, proving $\lim_{n\to\infty} e_n(d) = \min\{e_1(d), 2(2\pi - d)\}$.

## Key Steps and Discoveries

1. **Inspection of proposer materials:** Reviewed the full issue statement and companion repository (`proof.md`, `connector.py`, `blister.py`, `shoot.py`, `reject.py`, `log.md`). Confirmed the exact nonnegative excess density $D = (\kappa - p)^2 + 1 - p^2$, the Cauchy–Schwarz exclusion for $|W| \ge n + 1$, and the free tangential reversal bound $e_A \in (7.657576826899, 7.657576826901) > 2\pi$.
2. **Numerical diagnostics & hypothesis testing:** Computed the exact 1-parameter family of symmetric free-elastica inward blisters (`A1m`) and ran direct discrete L-BFGS optimizations of closed unit-speed curves in $\overline{D}$ for $n = 1, 2$ and $W \in \{0, 1, 2, 3\}$ across $d \in [0.035, 4.0]$. Found that the single-lobe inward blister crosses $2(2\pi - d)$ at $d_* \approx 0.048028$ with tiny angular span $\Delta\theta_* \approx 1.2821 \ll 2\pi$, and no $n = 2$ competitor ever beat $\min\{e_1(d), 2(2\pi - d)\}$.
3. **Wall-Excisability Lemma:** Constructed an exact rotation-contraction surgery $\tilde\gamma(g(s)) = e^{-i\psi(s)}\gamma(s)$ deleting any measurable subset $K_0 \subset K$ of measure $2\pi(n-1)$ from an arbitrary closed contact set $K$ (including Cantor sets) without increasing excess energy, verified in $W^{2,2}$ via the area formula and Riesz characterization.
4. **Global $BV$ regularity & torque conservation:** Using a compactly supported length-compensating field $\xi \in C_c^\infty(U)$ and the Implicit Function Theorem, established the global obstacle variational inequality for a single Lagrange multiplier $\Lambda \in \mathbb{R}$, Riesz–Markov representation $dG = -\gamma\,d\nu$ ($\nu \ge 0$ on $K$), global continuity $\kappa \in W^{1,1} \subset C^0$, the global torque identity $\gamma \times G - 2\kappa \equiv M$ via the $BV$ product rule, and constant contact curvature $\kappa \equiv \kappa_c \ge 1$ on $K$.
5. **Complete phase-plane classification & exact identities:**
   - Derived the exact tangency identity $\int_0^S (1 - \kappa)(\kappa^2 + \Lambda)\,ds = 0$ for all reflection-symmetric free excursions.
   - For **Case I ($\Lambda > 0$)**: proved purely analytically that $\kappa_m > \frac{3\pi/2 - \arcsin u_c}{\sqrt{2(1 - u_c^4)}} > 2.92$, whence $E(\eta_i)/L(\eta_i) > \frac{2.92^2}{2\sqrt{2}} - 1 > 2$ on every excursion, giving $L_{\text{free}} < \frac{1}{2}E(\gamma) < 2\pi$, $|K| > 2\pi(n-1)$, and $E(\gamma) \ge e_1(d)$ via Wall Excision.
   - For **Case II ($\Lambda \le 0$)**: eliminated every elastica type with $\alpha(\eta) > 0$ and $E(\eta) < 4\pi$:
     - Circles ($F = 0$): $\alpha < 0$.
     - Closed free elasticae: orbit-like never close by pairing; wavelike reduces to the unique figure-8 modulus $c_8$, where horizontal diameter $\le 2$ alone gives $\kappa_m \ge 2/(1 - c_8)$ and $E > 16.907 > 4\pi$.
     - Separatrix: $(2 - \kappa_c)\tanh u_c - u_c < 0$ identically.
     - Orbit-like: $(1 + \Lambda)\alpha/2 = \int_0^S (1 - \kappa)^2(1 + \kappa)\,ds > 0$ forces $\alpha < 0$ for $\Lambda \le -1$; exact pairing around $\phi = \pi/4$ rules out all four modes for $-1 < \Lambda < 0$.
     - Wavelike `A2m`($m=0$): ruled out via the exact derivative identity $-F'(\phi) - 2(\sin^2\phi - c)/\sqrt{1+\sin^2\phi-2c} = \cot^2\phi\sqrt{1+\sin^2\phi-2c} > 0$ for $F(\phi) = \cot\phi\sqrt{1+\sin^2\phi-2c}$.
     - Wavelike `A1p`/`A2p` ($m \ge 0$): same identity forces $c > c_8 > 0.39475$; eliminating $L_{\text{tot}}$ via $Y = B - cL$ removes the $c \to 1/2^-$ singularity and reduces by monotonicity in $c$ to a 1D function $g_{\text{A1p}}(u) \ge 12.921 > 4\pi$.
     - Wavelike `A1m`/`A2m`: for $c \in [0.35, 1/2)$, $E \ge 2B_{\text{hp}}(0.35)(2/0.65 - 0.65/0.70) > 13.576 > 4\pi$; for $c \in [0, 0.35]$, an analytic corner bound on $u_c \in [0.998, 1)$ gives $E > 22.133 > 4\pi$, and a 364-cell `mpmath.iv` Taylor-jet enclosure on $[0, 0.35] \times [0, 0.998]$ certifies $E > 14.227 > 4\pi$.
6. **Independent certification:** Implemented `verify_all.py` using pure-Python truncated Taylor-series interval arithmetic (`mpmath.iv`, 38 decimal digits) with whole-cell Lagrange remainders, independently certifying all proof inequalities (including Zhang–Cui's connector bound $2e_A > 15.315 > 4\pi$) in ~6.4 seconds.

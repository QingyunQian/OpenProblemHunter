# Derivation & Discovery Log (`PC-090670` Extended)

Chronological record of routes explored, barriers measured, breakthroughs, failed attempts, and self-audit fixes (redacted of local infrastructure details).

## 1. Initial Inspection of Prior Work (`#5032`, `#5588`, `#5605`, `#5930`)
- Read `#5605` (our earlier accepted solution on `[f_low, 2/5]` with revision-1 notes: `IV(13)` in Suite 4C, `f_rank2 = 0.005427361308062...` / exact rational `0.00542736130`, and restricting `t_low` uniqueness to `[1.90, 5.10]`).
- Noted two reviewer-facing points to fix cleanly in any extended submission:
  1. In Generalized Lemma IV.2 (Lemma 2.5), first deduce $\hat{s}_1^2 > 1/2 > \hat{s}_2^2$ from $H(\hat{s}^2) \le C(f) < 1$, prove the constraint is active, and *only then* conclude $\hat{s}_1 = c + \gamma(\hat{s}_2+\hat{s}_3+\hat{s}_4) \ge c$.
  2. Phrase the closed-form rank-2 bounds $F(f) < 1$ on $(0, 1)$ objectively (without overstated "refutation of folklore" wording).
- Read `#5930` (`proof.md`, `symmetric.md`, `local.md`, `transitions.md`): noticed that `#5930` proved exactness of the 1-variable Bell-side formula $F(f) = B(f)$ on $[29/40, 1] = [0.725, 1]$ using only the weak leading-probability cap $\lambda_1 \le q(f) = a_f^2$ and the comparison $H(c, 1-c-s_0^2, s_0^2) > H(L, 1-L)$.

## 2. Exploratory Scans of Routes 2A, 2B, and 2C
- **Pure `#5930` tightening** (replacing $H(L,1-L)$ by $B(f)$ in `H(q, 1-q-s_x^2, s_x^2) > B(f)`): only drops `0.725` to `~0.722` (at `0.725`, gap is `+0.006188`; at `0.720`, gap is `-0.004001`), because `(q, 1-q-s_x^2, s_x^2, 0)` ignores the singlet projection constraint!
- **Canonical relaxation tightness (`L2.1 + L2.2 + L2.3`, without $U_f(s_3)$)**: numerical scan found `diff = +1.05e-3` at `f = 0.50`, but a rank-2-like fake point `[0.89261, 0.10433, 0.00226, 0.00079]` slipped through at `f = 0.52` (`diff = -7.36e-4`).
- **Key synergy insight — combining `L2.1 + L2.2 + L2.3` with `#5930`'s $U_f(s_3)$**:
  - At `f = 0.52, s_3 = sqrt(0.00226) = 0.0475`, $U_f(0.0475) \approx 0.778 \ll 0.8926$, crushing the fake rank-2-like point immediately!
  - Conversely, on the Bell side `[0.685, 0.725]`, `L2.1 + L2.2 + L2.3` crushes the large-$s_3$ points that `#5930`'s weak $q(f)$ cap could not eliminate!
- **True Generalized Lemma IV.2 ceiling** (fixing an early script typo where `H112` was compared against `C(f)` instead of `C(c_{112})`):
  - `gamma = 0.08`: valid up to `f = 0.40802`
  - `gamma = 0.10`: valid up to `f = 0.42902`
  - `gamma = 0.15`: valid up to `f = 0.47063`
  - `gamma = 0.20`: valid up to `f = 0.50193`
  - `gamma = 0.30`: valid up to `f = 0.54624`
  - `gamma = 0.50`: valid up to `f = 0.59825`
  - `gamma = 1.00`: valid up to `f = 0.65185`
- **Failed attempt — Route 2A linear `gamma`-dual without $U_f(s_3)$**: even retaining $z$, exact Uhlmann fidelity, and non-linearized 4D Cauchy–Schwarz, the dual turns positive by `f = 0.45` (`+9.96e-4`) and `+4.97e-2` at `f = 0.50`.
- **Failed attempt — `gamma = 0.08 + U_f(s_3)` in 4-prob Lemma IV.2**: fails already at `f = 0.44` (`diff = -9.25e-4`) and `-6.03e-3` at `f = 0.48`.

## 3. Discovery of Lemma 2.1b (Marginal Schmidt-Gap Bound)
- Inspecting a surviving canonical relaxation point at `f = 0.535` (`[0.90322, 0.06912, 0.02574, 0.00192]`, `u_a = 0.1849, u_b = 0.1838`) revealed it violated the single-qubit marginal constraint $p_1 \tau_1 \le I_2 / 2$!
- That yielded the 3-line **Lemma 2.1b**: $u_a, u_b \le (1 - p_1)/p_1 \implies x^2 \le x^2 + z = 1 - \sqrt{(1-u_a^2)(1-u_b^2)} \le u_{\max}^2 \implies 0 \le x \le \min(1, (1-p_1)/p_1)$.
- **Exact canonical local-Hessian barrier check**: testing local perturbations `(x, eps) = t*(xf, ef)` near canonical `(a_f, b_f, b_f, b_f)` showed `slack/t^2 > 0` appearing at `f = 0.430` (`+4.2e-5`) with $K_0 x^2$ and at `f = 0.445` (`+6.5e-5`) with $z$-retained $4 c_X x^2$ (while staying `0` at `f = 0.440` with $4 c_X x^2$). With `U_f(s_3)` and Lemma 2.1b, far-from-canonical points are eliminated up to `~0.48`, but the local `(x, eps)` cross-term blocks pure `L2.1+L2.2+L2.3` above `~0.44`.
- **Failed attempt — capped-$x$ Eq. (4.4) with `gamma = 0.12..0.51`**: even with $x \le (1-p_1)/p_1$, linearized Eq. (4.4) stayed slightly positive (`+4.3e-5` at `f = 0.40, gamma = 0.12`; `+2.8e-3` at `f = 0.50, gamma = 0.20`).
- **Decision**: keep Theorem 2 sharp and clean on `[1/4, 2/5]` (1,800 exact rational Bernstein–SOS coefficients, zero subdivision, plus all `#5605` fixes) and focus the major new theorem on the Bell-side extension below `0.71`!

## 4. Breakthrough on Theorem 5: Bell-Side Extension to `[69/100, 1]`
- Adding `L2.1 + Lemma 2.1b + L2.2 + L2.3 + U_f(s_3)` on the Bell side for $s_3 \ge s_{\mathrm{cut}} = 1/5$ eliminated ALL competing spectra down to **`f ≈ 0.686`**, giving a huge margin at `f = 69/100 = 0.69` (`T_f(1/5) - H(L,1-L) >= 5.29e-3`).
- Designed a **100% outward-rounded branch-and-bound proof** and iteratively tightened it across 7 prototypes:
  1. Initial 6D B&B (`p1, s3, p4, rho, eps, x`) hit 200k nodes/slice because individual-coordinate entropy lower bounds broke $\sum p_i = 1$ and mixed `r_l`/`r_h` in $R^2$.
  2. Replaced coordinate-wise entropy with the **exact 4-line majorization lower bound** $H(p) \ge H(p_1^*, p_2^*, p_{3,l}, p_{4,l})$ (zero rounding loss!).
  3. Rewrote $R^2 = 1 - \rho^2 c_r$ with $c_r = \frac{1}{2} - \frac{1}{4}(\cos\epsilon - x\sin\epsilon)^2 \in [\frac{1}{4}, \frac{1}{2}]$ (eliminating `r_l`/`r_h` cancellation!).
  4. Replaced the loose Abel sphere relaxation (which violated $\|w\|_2^2 \le R^2$) with the **exact 1-line Lagrangian Cauchy–Schwarz dual** $\alpha W_1 + \beta L_{12} + R \sqrt{(s_2 - \alpha - \beta)^2 + (s_3 - \beta)^2 + s_4^2}$.
  5. Proved exact monotonicity in $\eta$ and $x$ whenever $s_1 \ge \beta + \sqrt{2/3}\, N_{\alpha,\beta}$ (condition `(M-eta)`), and monotonicity in $\rho$ whenever $A_+ \ge N_{\alpha,\beta} c_r / \sqrt{1 - c_r}$, collapsing 6D to 4D `(p1, s3, s4, t)`.
  6. Switched branching from $p_4$ to $s_4 = \sqrt{p_4}$ to remove the $\sqrt{p_4}$ slope singularity at $p_4 = 0$.
  7. Converted the entire B&B loop to **pure arbitrary-precision Python integers at scale $S = 10^{15}$** with `math.isqrt`, rational Weierstrass $t = \tan(\epsilon/2) \in [0, 5/12]$, and a proved 10-term `atanh` upper bound on $\ln(p/S)$ (`|z| <= 1/5`, tail `< 2.1e-16 < 1/S`).
- **Self-audit catches fixed before final run**:
  - Fixed `sin_l`/`sin_h` denominator rounding (`tl2_hi` in `sin_l`, `th2_lo` in `sin_h`) for strict ULP soundness.
  - Accounted for the slight overhang $\cos\epsilon - x\sin\epsilon \in [-0.006, 1]$ at $t = 5/12 > \tan(\pi/8)$ via `d_abs_hi = max(|d_raw_hi|, |d_raw_lo|)` and verified `(M-eta)` handles negative $\rho\cos\epsilon - \eta$ automatically.
  - Replaced `assert ... > HL_725.hi` on an `IV` object with `.lo > HL_725.hi` in Suite 5A.
  - Verified `s3_hi0 = 45/100 > sqrt((1 - 0.60)/2) = 0.4472` covers the full domain.
- **Final result on `[69/100, 29/40]`**: 14 slices, **821,088 certified nodes**, **0 surviving boxes**, `19.64s` wall time (`36.07s` for all 5 suites including 4,000 random complex purifications, 1,800 exact rational Bernstein–SOS coefficients, and 800 unrestricted complex `(4,4)` L-BFGS runs).
- Independently verified `#5930`'s left test point $f_* = 0.68070326288, t_* = 0.386427312$ in 50-digit IV: $(\ln 2)(B(f_*) - J(f_*, t_*)) \ge 3.955222 \times 10^{-12} > 3 \times 10^{-12}$, narrowing the 4th-transition bracket from $(0.68070326288, 29/40)$ to $(0.68070326288, 69/100)$ (**79.01%** width reduction).

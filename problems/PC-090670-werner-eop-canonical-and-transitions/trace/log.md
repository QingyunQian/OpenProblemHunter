# Derivation and Verification Log (`PC-090670`)

This log records the genuine research, discovery, auditing, and verification trajectory for our partial solution to `PC-090670` (*The complete one-copy entanglement-of-purification function of two-qubit Werner states*). All local paths, machine identifiers, and operational details have been omitted.

---

## Phase 1: Literature Review & Baseline Analysis

1. Opened and studied the primary references cited in `#5032`:
   - Terhal, Horodecki, Leung, and DiVincenzo (`arXiv:quant-ph/0202044v3`), establishing $E_P$ ancilla dimension sufficiency $(4, 16)$ and initial two-qubit Werner numerical bounds.
   - Christandl and Winter (`arXiv:quant-ph/0501090v2`), proving $E_P(W(0)) = 1$ via symmetric-support weak monotonicity.
   - Chen and Winter (`arXiv:1206.1307v1`), proving the regularized ensemble upper bound and reporting numerical hints that $E_P(W(f)) \approx 1$ near $f = 0$.
   - Baghali Khanian and Negari (`arXiv:2610.03630v1`), proving canonical optimality $E_P(W(f)) = C(f)$ on $[1/64, 1/4]$ via symmetric-extension overlap (Lemma IV.1), four-probability entropy minimization for $c \ge 1/4$ (Lemma IV.2), and nonadditivity on $[1/64, f_*)$ ($f_* \approx 0.017086$), plus disproving Lemma 2 of `arXiv:2609.29539`.
2. Reformulated arbitrary finite-dimensional complex purifications $|\psi\rangle_{AA'BB'}$ of $W(f)$ via the $(2d_{A'}) \times (2d_{B'})$ reshaped amplitude matrix
   $$X = \frac{1}{\sqrt{2}}\left(\sqrt{f}\,I_2 \otimes M_0 - \sqrt{\frac{1-f}{3}}\sum_{k=1}^3 \sigma_k \otimes M_k\right), \qquad \operatorname{Tr}(M_\mu^\dagger M_\nu) = \delta_{\mu\nu},$$
   whose singular values are the exact Schmidt coefficients $s_i = \sqrt{p_i}$ across $AA' : BB'$.

---

## Phase 2: Global Unrestricted Numerical Discovery & Exact $\mathrm{U}(1)$-Covariant Reduction

1. Ran multi-start Riemannian/polar Stiefel-manifold L-BFGS optimizations on $\mathcal{V}_4(\mathbb{C}^{16})$ ($d_{A'} = d_{B'} = 4$, 1,850 runs initially, later 3,600 runs across 30 values of $f \in (0, 1)$, after fixing a conjugate-transpose bug in the initial analytic gradient and verifying finite-difference agreement to $2 \times 10^{-8}$).
2. Discovered that across the entire interval $(0, 1)$, the numerically optimal purification falls into exactly four distinct regimes, all invariant under axial $\mathrm{U}(1)$ rotations $e^{i\phi\sigma_z} \otimes e^{i\phi\sigma_z}$ and supported on ancilla dimensions $(2,2)$ or $(2,3)$:
   - **Regime I** ($0 < f \le f_1 \approx 0.0054280$): 2-parameter $(2,3)$ family `Type I` with $\mathrm{U}(1)$ charges $Q_{A'}=(0,1)$, $Q_{B'}=(0,1,2)$. Setting $\tan\theta = v/u$ and $\cos\phi = v/u$ yielded the exact closed-form rank-2 upper bound $h_2(\frac{1+8f}{2(1+2f)}) < 1$ on all of $(0, 1/4)$, refuting the literature folklore that $F(f) = 1$ on $[0, 0.004]$.
   - **Regime II/IIIa** ($f_1 \le f \le f_2 \approx 0.5988310$): 0-parameter canonical purification $C(f)$.
   - **Regime IIIb** ($f_2 \le f \le f_3 \approx 0.6807033$): 1-parameter $(2,2)$ axial-broken family with closed-form Schmidt amplitudes $s_{1,3}(\epsilon), s_{2,4}(\epsilon)$. Computing $H''(0)$ analytically yielded the exact bifurcation equation $\frac{(r+3)(1+4r-r^2)}{4}\ln\frac{r+3}{r-1} = (r+1)^2$ ($r = \sqrt{3f_2/(1-f_2)}$), proving $F(f) < C(f)$ throughout $(f_2, 1)$.
   - **Regime IV** ($f_3 \le f < 1$): originally a 3-parameter $(2,3)$ family (`Type IV`, $Q_{A'}=(0,1)$, $Q_{B'}=(0,1,0)$), analytically reduced to **1 parameter** $s = \sqrt{2f}|\sin\theta|$ by annihilating the $Q = +3/2$ block ($\cos\alpha = -(v/u)\tan\theta$) and optimizing $\phi$ in closed form via Cauchy–Schwarz. Specializing to $\det G(s) = 0$ gave the mirror closed-form rank-2 upper bound $h_2(\frac{3}{2(1+2f)}) < 1$ on all of $(1/4, 1)$.
3. Verified that across 3,600 unrestricted complex $(4,4)$ L-BFGS runs, no purification improved upon these $\le 2$-variable $\mathrm{U}(1)$-covariant families by more than $3.03 \times 10^{-15}$.

---

## Phase 3: Theorem 1 — Exact Sharp Lower Extension Below $1/64$

1. Analyzed the exact KKT conditions of [4, Lemma IV.2] below $c = 1/4$: strict convexity of $\psi(x) = 4x\ln x + (2 - 2\lambda)x$ restricts positive unequal-tail stationary points to exactly Case $(1,1,2)$ and Case $(1,2,1)$, both obeying $\frac{u\ln u}{u+1} = \frac{t\ln t}{t-1}$.
2. Found that Case $(1,2,1)$ peaks at $c_{\max} \approx 0.148249$ ($f \approx 0.005494$) and Case $(1,1,2)$ peaks at $c_{\mathrm{pk}} \approx 0.222929$ ($f_{\mathrm{pk}} \approx 0.012424$), while its entropy $H_{112}(t)$ remains strictly above $C(f(t))$ down to $t_{\mathrm{low}} = 5.0162834145749043\ldots$, corresponding to $f_{\mathrm{low}} = 0.011521874254772943\ldots < 1/64$.
3. Derived the Envelope Theorem identity $D'(t) = -\frac{c'_{112}(t)}{\ln 2}(\nu_{112}(t) - \nu_{\mathrm{can}}(c_{112}(t)))$ to certify strict monotonicity around $t_{\mathrm{low}}$ and accelerate 50-digit outward-rounded interval verification via Mean-Value enclosures across all $t \in (1, \infty)$ (plus analytic tail bounds for $t \ge 6$ in Case $(1,2,1)$ and $t \ge 30$ in Case $(1,1,2)$).

---

## Phase 4: Theorem 2 — Discovering & Auditing the Global Lower Bound on $[1/4, 2/5]$

1. **Failed early attempts:** Extending Lemma IV.1 directly to $f > 1/4$ fails because $W(f)$ is singlet-dominated rather than symmetric-dominated. A naive Gram bound on the antisymmetric projector eliminated rank-2 competitors but failed at rank 3.
2. **Singlet projection + Variance-penalized Ky Fan interlacing:** Projecting onto the singlet sector gave $\hat{Z} = \frac{1}{\sqrt{2}} I_2 \otimes M_0$ ($\sum_{j\ge 1}\sigma_j^2 = 1$), $\sqrt{f} \le s_1 \eta + \sum_{k\ge 1} s_{k+1}\tilde{z}_k$. Using the universal nonnegativity $(\sigma_j - \sigma_1)(\sigma_j - \sigma_2) \ge 0$ for all $j \ge 1$ yielded the exact dimension-independent Frobenius bound $\|\tilde{Z}\|_F^2 \le 1 + \eta^2 - \sqrt{2}(\sigma_1+\sigma_2)\eta + \sigma_1\sigma_2 = 1 - \frac{1}{2}\rho^2 + (\rho\cos\epsilon - \eta)^2 =: R^2$, together with phase-aligned trace-norm Ky Fan compression $\tilde{z}_1 + \tilde{z}_2 \le \sqrt{2}\sigma_1 + \sigma_2/\sqrt{2} - \eta$.
3. **Three critical paranoid audit catches:**
   - *Catch 1 ($\rho = \sqrt{\sigma_1^2+\sigma_2^2} < 1$):* Decreasing $\rho < 1$ increases $R^2$ while decreasing $\eta$; we kept $\rho \in [0, 1]$ completely unconstrained throughout.
   - *Catch 2 (Complex phase of $\zeta = \langle u_1|\hat{Z}|v_1^*\rangle$):* Replaced $\operatorname{Re}\zeta$ with $\eta = |\zeta|$ and applied a unitary phase rotation $D = \operatorname{diag}(e^{-i\theta}, 1, 1)$ to the $3\times 3$ compression $C_2$ so every trace-norm bound holds identically for arbitrary complex purifications.
   - *Catch 3 ($\mu = 0$ local instability at tiny $u \to 0^+$):* A second-order Taylor audit revealed a tiny $O(10^{-8})$ violation at $u = 10^{-4}$ when the Uhlmann fidelity bound was not coupled into the dual with a positive Lagrange multiplier $\mu > 0$. Introducing $\mu = 1 + \gamma - \kappa(a_f - b_f) > 0$ eliminated this instability completely and yielded a strictly negative definite local Hessian across $[1/4, 2/5]$.
4. **Three key algebraic breakthroughs making the proof 100% rigorous and elementary:**
   - **Global Quadratic Uhlmann Factorization (Lemma 2.1):** Discovered $(1 - AB)^2 - (1-A^2)(1-C^2) - 2(1-AB)(AC-AB) = (C-A)^2 - A^2(C-B)^2 \ge 0$ for $0 \le A \le B \le C \le 1$, collapsing the three Bloch variables $(u_a, u_b, d_c)$ to the single scalar $x = \kappa_1 - \kappa_2$ with $s_1 \le a_f - K_0(f) x^2$.
   - **Arbitrary-Dimension Tail Split (Lemma 2.3):** Handled $Q > p_3$ completely without dimension bounds by separating $p_2 \le (1-p_1)/3$ (immediate majorization bound) from $p_2 > (1-p_1)/3$ (replacing $(p_3, Q)$ with $(\tilde{p}_3, \tilde{p}_3)$ and bounding $w_1 + \sqrt{(R^2 - w_1^2)/2} \le \frac{1}{4} + \frac{1}{2}R^2 + W_1 - \frac{1}{2}W_1^2$).
   - **Abel Summation + Exact Rational Bernstein–SOS Certificate (Lemma 2.4):** Eliminated all square roots, `min`/`max` branches, and isotonic projections via Abel summation, plain 4-term Cauchy–Schwarz, $\sqrt{\kappa^2+\Delta} \le \kappa + \Delta/(2\kappa)$, affine envelopes in $\beta = b_f/a_f \in [0, 47/500]$, and Weierstrass substitution $t = \frac{5}{12} u$ ($u \in [0, 1]$). With $(\gamma, \kappa) = (\frac{2}{25}, \frac{2}{5})$ and one explicit SOS square in Mode A, all 8 resulting degree-$(4,8,4)$ rational polynomials have **zero positive Bernstein coefficients** (all 1,800 exact `fractions.Fraction` coefficients $\le 0$, zero subdivision).
5. Combined with Generalized Lemma IV.2 for $\gamma = 2/25$ (certified via 400 interval slices on $(1, 10]$ + analytic tail for $t \ge 10$) to complete Theorem 2 on $[1/4, 2/5]$.

---

## Phase 5: Independent End-to-End Verification

Built self-contained `verify.py` (using pure Python standard-library 50-digit `decimal` outward-rounded interval arithmetic and exact `fractions.Fraction` Bernstein certificates, plus `numpy`/`scipy` for matrix checks and the 800-run unrestricted complex $(4,4)$ adversarial cross-check) and executed it with all assertions active (`7.08s`, exit code `0`, zero violations across all four suites).

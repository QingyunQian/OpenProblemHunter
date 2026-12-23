# Research Log — PC-090321 (`#3036`, building on `#3170`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Summary of Investigation

1. **Literature review & problem framing:**
   - Read `#3036` and `#3170` in full, verifying `#3170`'s pure-state reduction (Theorem 1) and three-setting binary obstruction (Theorem 4: every three-qubit state has an edge with $\|T\|_F^2 \le 1$, which implies $3\times 3$ binary locality).
   - Opened primary references verbatim: Terhal–Doherty–Schwab (`quant-ph/0210053`), Collins–Gisin (`quant-ph/0306129`), Acín–Gisin–Toner (`quant-ph/0606138`), Brunner–Gisin (`0711.3362`), Myhr–Lütkenhaus (`0812.3667`), Vértesi–Bene (`1007.2578`), Pisier (`1101.4195`), Chen–Ji–Kribs–Lütkenhaus–Zeng (`1310.3530`), Hirsch et al. (`1512.00262`, `1609.06114`), Nguyen–Vu (`1604.03815`), Zambrini Cruzeiro–Gisin (`1811.11820`), and Designolle et al. (`2302.04721`).

2. **Discovery of Theorem 1 (Canonical Weakest-Edge Unification & All $2\times\infty$ Arbitrary-Outcome POVMs):**
   - From the pure-state purity identity $\operatorname{Tr}(\rho_{AB}^2) = \operatorname{Tr}(\rho_C^2)$, derived $\|T_{AB}\|_F^2 = 1 + 2\|c\|_2^2 - \|a\|_2^2 - \|b\|_2^2$ and cyclic permutations.
   - Observed that choosing $C = \arg\min_{X\in\{A,B,C\}} \operatorname{Tr}(\rho_X^2)$ simultaneously minimizes $\|T_e\|_F^2 \le 1$ and satisfies $\operatorname{Tr}(\rho_{AB}^2) \le \min(\operatorname{Tr}\rho_A^2, \operatorname{Tr}\rho_B^2)$ on the rank-$\le 2$ marginal $\rho_{AB}$.
   - Constructed a self-contained Intermediate Value Theorem proof of two-sided $2$-symmetric extendibility using a product ket in $\operatorname{supp}(\rho_{AB})$ and Myhr–Lütkenhaus's spectrum condition, yielding exact LHV models for all $(2, m, d_A, d_B)$ and $(m, 2, d_A, d_B)$ arbitrary-outcome POVM menus via Terhal–Doherty–Schwab.
   - Proved exact sharpness at $k = 2$ on the $|W_3\rangle$ marginal $\tau_3$ via a four-line support-subspace bound ($4k/3 \le 2\sqrt{k} \iff k \le 9/4$).

3. **Discovery & Exact Certification of Theorem 2A ($I_{4322}^3 \le 0$) and Theorem 2B (Centered $I_{4322}^{1,2}$):**
   - Adversarial joint optimization over all $16$-parameter two-qubit density matrices $\rho \succeq 0$ with $\|T\|_F^2 \le 1$ gave $0.0000000000$ for all orientations of $I_{4322}^1, I_{4322}^2, I_{4322}^3$ and $I_{4422}^{\mathrm{CG}}$.
   - Proved the degenerate binary POVM reduction to rank-$1$ projective measurements (Lemma 2.2) and the four-line Minkowski Positivity Lemma $a_z^2 + \|T^T x_A\|_2^2 \le 1$ (Lemma 2.1).
   - For $I_{4322}^3$: Lemma 2.1 completely eliminated $(a, b)$, reducing $2 I_{4322}^3 \le 0$ to $A + B + C \le 3$. Found the exact polynomial weight triple $w_1 = 1 + d^2 - d\alpha - \delta$, $w_2 = 1 + d\alpha$, $w_3 = 1 - d^2 + \delta$ with $\delta = \frac{1}{4}(1-\rho^2)\max(d(d-\alpha), 0)$, proved monotonicity in $\beta^2$ to reduce both $M_p$ and $M_q$ to $2\times 2$ matrices, proved Region 1 ($\alpha \ge d$) purely analytically via four-line sum-of-squares identities, and certified Region 2 ($\alpha \le d$) split along the boundary zero curve $\alpha = -d$ into Subregions 2A ($\alpha \in [-d, d]$) and 2B ($\alpha \in [-1, -d]$) via **exact arbitrary-precision integer Bernstein polynomial expansions at depth $0$** (`min(B_int) = 0 >= 0` on all six polynomials with zero subdivisions and zero floating-point rounding).
   - For $I_{4322}^1$ ($c \le \frac{1}{2}$) and $I_{4322}^2$ ($d \le \frac{1}{3}$): proved both regimes purely analytically, including the five-line Triangle Perimeter Lemma $\sum_{i<j}\|T(v_i - v_j)\|_2 \le 4\|T\|_F$ via $4 - \frac{(3-t)(3+t)^2}{8} = \frac{(t-1)^2(t+5)}{8} \ge 0$.
   - *Dead ends & lessons documented:* Single-axis positivity without full $4\times 4$ coupling leaves positive slack on off-center $I_{4322}^1$ ($c > \frac{1}{2}$) and $I_{4322}^2$ ($d > \frac{1}{3}$); we restrict Theorem 2B strictly to the completely proved centered regimes and state the off-center regimes transparently as open sub-targets.

4. **Discovery of Theorem 3 (All-$m\times n$ Correlation Polytope $\mathcal{P}(v_W)$, $\tau_3$, and Rank-$2$ Barrier):**
   - Combined $(1, 0, 0)$, Krivine's $K_G(2) = \sqrt{2}$ vertex $(\frac{1}{\sqrt{2}}, \frac{1}{\sqrt{2}}, 0)$, and Werner all-projective LHV vertices $(v_W, v_W, v_W)$ ($v_W = 0.6829$ analytic; $v_W = \frac{11}{16}$ exact rational) to form the exact correlation-LHV polytope $\mathcal{P}(v_W)$, certifying $\tau_3$ strictly inside ($g_{11/16}(\tau_3) = \frac{16}{33} + \frac{\sqrt{2}}{3} \approx 0.95625 < 1$) and showing $92.79\%$ of Haar three-qubit pure states have $e^* \in \mathcal{P}(\frac{11}{16})$.
   - Proved the spherical-integral upper bound $\|T\|_{\mathrm{Groth}} \le g_{\mathrm{NV}}(T)$.
   - *Dead end turned into Theorem 3D:* Attempting finite-polyhedron shrinking on the rank-$2$ state $\tau_3$ revealed a structural kernel product-state barrier ($\langle 11|\sigma_{\mathrm{iso}}|11\rangle = -\frac{1-\eta}{6\eta} < 0$ and $\det(\sigma_{\mathrm{pure}, \{01,10\}}) = -\frac{1-\eta}{9\eta^2} < 0$ for all $\eta < 1$).

5. **Independent Verification:**
   - Executed `verify_all.py` (without `-O`) confirming every analytic identity, exact `Fraction` equality (`0/1` residual), depth-$0$ exact integer Bernstein certificate, explicit IVT two-sided $2$-symmetric extension ($400$ sides), exact $128$-strategy deterministic local bounds, positive quantum violation controls on $|\Phi^+\rangle$, and stress tests with zero errors.

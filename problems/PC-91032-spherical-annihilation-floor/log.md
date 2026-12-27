# Research Log — PC-91032 (Spherical Dark Matter Annihilation Floor in Every Aperture)

## Chronological Summary

1. **Problem intake & literature review:**
   - Verified zero competing solution issues on Physics Commons for `PC-91032` (`#9199`).
   - Cloned and inspected the proposer's pinned repository `https://github.com/DelicateNorman/spherical-annihilation-floor` at commit `0c65832f74e513965fe90c85874b083ac31dc7cd` (`proof.tex`, `verify.py`, `independent.py`, `audit.md`, `output.txt`).
   - Studied the three local velocity bounds, the weighted virial inequality $\mathcal{A}_g(M) \ge 0$, the full-sphere adjoint weight $g_1$, the $e = 1/50$ mass-crossing counterexample to $M \ge M_*$, and the square-root corner obstruction noted in Section 9 of `proof.tex`.

2. **Diagnostic testing (counterexample search vs. structural positivity):**
   - Built cancellation-free quadrature for $J_b(\rho)$, ball integrals $B_s(\rho) = 4\pi \int_0^s r^2 \rho(r)^2 dr$, and the central line-of-sight limit $I_0(\rho) = \int_0^1 \rho(r)^2 dr$.
   - Tested broad families of admissible anisotropic halos $f(E, j)$ (angular-momentum step cutoffs, two-component mixtures, Osipkov–Merritt models, linear/quadratic $(1 - \alpha j)_+^p$ profiles, combined $E$- and $j$-steps). Every tested halo satisfied both $J_b(\rho) \ge J_b(\rho_*)$ and the stronger ball inequality $B_s(\rho) \ge B_s(\rho_*)$ for all $s, b \in (0, 1]$.

3. **Key theoretical breakthroughs:**
   - **Adjoint & spectral test:** Computed the exact adjoint virial weights $g_w$ for both $w_b(r)$ and the sharp ball indicator $\mathbf{1}_{r \le s}$. Discovered that $H_s > 0$ and $g_s - r g_s' > 0$ hold for every $s \in (0, 1)$, and that rewriting the weighted virial inequality in homogeneous form $Q_g(M) \ge \frac{1}{2} g(1)$ makes $M_*$ an exact generalized eigenvector of $(Q_{g_s}, B_s)$ with eigenvalue $1$ and second eigenvalue $\le 0.24$.
   - **Exact Ground-State Identity:** Factoring out the positive null vector via $M(r) = M_*(r) \phi(r)$ and subtracting the unconstrained Euler–Lagrange identity at $\delta M = M_* \phi^2$ yielded the exact representation (4) for $B_s(\rho) - Q_{g_s}(M)$, immediately explaining why monotonicity $-H_s'(r) \ge 0$ on $(s, 1]$ and the downward jump $H_s(s^-) - H_s(s^+) = 2 \rho_*(s)/p(s) > 0$ control the entire outer region $[s, 1]$ where the ball weight vanishes.
   - **Two-function separability:** Exploiting linearity of the linearized Lane–Emden operator $L[h] = h'' + \frac{2}{t} h' + \frac{3}{2}\sqrt{U} h$ and introducing the nonsingular second solution $\tilde{h}_1(t) = t h_1(t)$ reduced the entire two-variable $(r, s)$ family $\{g_s, H_s\}$ to two-term affine combinations of fixed 1D functions on $[0, R]$, controlled by scalar convexity envelopes $\kappa(s) \in [0.914, 1.221]$ (outer) and $d(R s) \in [d_{\min}(r), d_{\max}(r)]$ (inner).
   - **Pure 1D Young + weighted Cauchy–Schwarz reduction:** Splitting the inner positive part $H_s'(r) \le d(R s)_+ H_{\text{hom}}'(r)$ with Young parameter $\alpha = 0.685$, absorbing the outer jump against $\tilde{C}_1(s) < 0.685$ (whose analytic $s \to 1^-$ limit is $\frac{5}{8} = 0.625$), and applying Cauchy–Schwarz with weight $x^2$ reduced the remaining inner error to a single 1D envelope $\Lambda_{\text{magic}}(x) < 0.92 < 1$.
   - **Layer-cake corollary:** Integrating $B_s(\rho) \ge B_s(\rho_*)$ against $-w_b'(s) > 0$ over $s \in [b, 1]$ eliminates the square-root corner completely and proves $J_b(\rho) \ge J_b(\rho_*)$ for every $0 < b < 1$ (plus strict uniqueness and the $b \to 0^+$ central line-of-sight floor).

4. **Rigorous interval-arithmetic verification (`verify_all.py`):**
   - Implemented a complete self-contained `mpmath.iv` (26 dps) interval verifier with degree-32 central series and explicit Cauchy tails, 311-cell order-22 forward Taylor-jet marching, tight root enclosure ($R, A, D, J_1, c_1, M_2(R)$ to 12–13 digits), surface Picard + backward order-22 Taylor marching for $(\tilde{h}_1, K_0, K_1, d, P_{-2})$, division-free polynomial numerator certification for Certs 1–6, cancellation-free $Y(p)$ / $Y''(p)$ surface bounds, 7/7 negative controls, and independent SciPy cross-checks.
   - Verified clean full pass with zero failures and exact `SHA256SUMS` integrity.

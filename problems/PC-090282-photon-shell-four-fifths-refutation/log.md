# Research Log — Physics Commons PC-90282

1. **Problem & Primary Literature Inspection**
   - Retrieved full text and comments of Physics Commons Issue `#2740` (`PC-90282`).
   - Downloaded and inspected the published open-access PDF of Andréasson–Fajman–Thaller (AFT, *Ann. Henri Poincaré* **18**, 2017, pp. 681–705) and the PDF + LaTeX source of Gundlach (*Phys. Rev. D* **94**, 2016, 124046; `arXiv:1610.08908`).
   - Rendered and visually inspected pages 686–687 (equations (2.8)–(2.22)) and pages 702–703 (Figures 1–3) of AFT (2017) to verify every constant, exponent, and numerical table entry without OCR/extraction ambiguity.

2. **Exact Scaling Reduction & Closed-Form Kinetic Integrals**
   - Re-derived AFT (2.17)–(2.19) directly from the 3D momentum-space integrals (2.8)–(2.10), confirming exact match to AFT's normalizations.
   - Factored out $r^{-4}$ via $\xi(r) = e^{\gamma(r)} = r e^{y(r)}/\sqrt{L_0}$, reducing the 4-parameter $(A, E_0, L_0, y_0)$ system at fixed $(k, \ell)$ to a single-parameter 2D ODE in $(w, \xi)$ parameterized by $\kappa = 4\pi A c_\ell L_0^{\ell+1} e^{2 y_0}$.
   - Discovered that for $\ell = -\frac{1}{2}$ and any $k \ge 0$, both $F_{k,-1/2}(\xi)$ and $G_{k,-1/2}(\xi)$ evaluate in elementary closed form; in particular, at $k = 0, \ell = -\frac{1}{2}$ they are exact cubic polynomials $F_{0,-1/2}(\xi) = (\xi^3 - 1)/3$ and $G_{0,-1/2}(\xi) = (\xi^3 - 3\xi + 2)/3$.
   - Derived the exact trace-free differential identity $\frac{d}{d\xi}(G_{k,\ell}(\xi)/\xi) = \frac{2\ell+3}{\xi^2} F_{k,\ell}(\xi)$ and the exact Schwarzschild vacuum-gap factorization $\xi_S(z R_1)^2 - 1 = \frac{(z-1)[(1-w_1)z^2 + (1-w_1)z - w_1]}{z(1-w_1/z)}$, proving an open exterior vacuum gap $(R_1, R_{\mathrm{re}})$ exists iff $w(R_1) = 2M/R_1 > 2/3$.

3. **Exploratory Parameter Sweep & Key Discovery**
   - Reproduced AFT (2017) Figure 1 ($R_0 \approx 0.5371$, $R_1 \approx 0.6971$, peak $\rho \approx 0.817$ at $r \approx 0.625$) and all 42 cells of Figure 3 (exact `•`/`×` shell boundary match in 42/42 cells).
   - Swept the shell-formation threshold $\kappa_{\min}(k, \ell)$ across $k \ge 0, \ell \ge -\frac{1}{2}$ and discovered that Conjecture 1.1 is **false** on an entire open 3D region near $(k, \ell) = (0, -\frac{1}{2})$:
     - At $(k = 0, \ell = -\frac{1}{2})$, $\Gamma_{\min} \approx 0.7846 < 0.8$ (margin $> 0.015$).
     - Smooth $C^1$-matter / $C^2$-metric ($q = k + \ell + \frac{3}{2} > 1$) and strictly interior ($k > 0, \ell > -\frac{1}{2}$) counterexamples also exist (e.g., $k = \frac{1}{5}, \ell = -\frac{2}{5}, \kappa = \frac{39}{2}$ has $\Gamma \approx 0.7953 < 0.8$).
     - Remarkably, AFT's own starred cell `0.80*` in Figure 3 ($k = 0, \ell = -0.1, L_0 = 0.05, y_0 = 0.22, A = 1$) already has true global compactness $\Gamma \approx 0.79928 < 0.8$, obscured by two-decimal rounding.

4. **Rigorous Interval-Arithmetic Validation & Bug Fixes**
   - Built a 100% rigorous Picard–Lindelöf rough-enclosure + Lohner-QR mean-value Taylor integrator in outward-rounded `mpmath.iv` arithmetic.
   - Caught and resolved three implementation issues during prototyping:
     1. Naive axis-aligned interval Taylor suffered wrapping explosion; resolved via 2D Lohner-QR frame orthogonalization and forward-mode AD for exact Jacobians.
     2. Rough-enclosure iteration initially inflated the hull `hull(B, Pic)` rather than `Pic`, causing divergence at step 0; fixed to inflate `Pic` directly so Picard contraction converges in 2–3 iterations.
     3. Pure Order-2 stepping on general $(k, \ell)$ had slow convergence and an uncapped step-halving loop at crossing; replaced with a Hybrid Order-6 (interior, via J.C.P. Miller's power-series recurrence and Leibniz alternating binomial-Beta series tails) / Order-2 (boundary, exploiting $C^1$ continuity of the physical RHS across $\xi = 1$ for $q > 1$) integrator with exact dyadic step sizes and clean crossing-union termination.
   - Added 32-subinterval peak refinement and 44-step interval bisection for Counterexample 1, tightening $\Gamma$ to 7+ certified digits ($[0.7858454398, 0.7858461048]$) and $t_1, w(R_1), R_{\mathrm{re}}/R_1$ to 12+ certified digits.

5. **Final Independent Verification**
   - Assembled standalone zero-network `verify_all.py` covering symbolic identities (SymPy), 40-digit quadrature validation of `PolytropeFG`, all five rigorous `mpmath.iv` certificates (CE1, CE2a, CE2b, CE3, CE4), independent direct integration in original AFT $(r, m, y)$ coordinates (checking trace-free and TOV residuals to $10^{-10}$–$10^{-19}$), AFT Fig. 1 & Fig. 3 reproduction, and three negative controls.
   - Executed `python3 -I verify_all.py` cleanly with exit code 0 in 61.56s and saved full output to `verification_output.txt`.
   - Wrote complete self-contained `proof.md`, `sources.md`, and `log.md`, and ran a zero-leak audit across all five deliverable files.

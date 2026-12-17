# Work Log — PC-90203

## Chronological Summary of Investigation

1. **Primary Source Retrieval & Baseline Audit**
   - Retrieved Physics Commons Issue #2135, the proposer's pinned repository materials (`DelicateNorman/pc-open-questions-20261216`, commit `2d062fcf14f4bd8f4bfb275e2d5ace35b162e4d3`, directory `hardy/`), F. L. A. Visconti's preprint (`arXiv:2612.15229v1`, 9 December 2026), and M. R. Schulz's preprint (`arXiv:2611.34845v1`).
   - Verified all benchmark formulas ($P(a)$, $F(a)$, $C_a$), endpoint limits, and the unique crossing $a_c \in (0.74854895974, 0.74854895975)$ via Legendre duplication ($\frac{d}{da}\ln(F/P) > 17/48 > 0$ on $(0, 2)$).

2. **Exploratory Few-Body Attacks and Dead Ends Caught**
   - *Dead end 1 (Multiscale $N = 3$ recoil):* Tested adding a third fermion at large scale $L \gg 1$ around a tight odd 2-body pair. Found that for $b = 3 + a > 2$, pair center-of-mass recoil kinetic energy scales as $|q - k/2|^b + |q + k/2|^b - 2|q|^b \sim |q|^{b-2}|k|^2 \sim L^{-2} \gg L^{-b}$, overpowering the $O(L^{-b})$ attractive potential gain.
   - *Dead end 2 (Few-body correlated trials at $a = 1$):* Tested $N = 3$ explicitly correlated Gaussians (ECG), Jastrow–Slater, and Faddeev-type trials at $a = 1$ ($b = 4$). Caught and fixed a float64 determinant-cancellation bug in Mellin-exact ECG; after fixing it, all tested $N = 3$ trials remained strictly above $P(1) = 25/8$.
   - *Dead end 3 (Two-region disjoint BCS ansatz):* Tested combining a high-momentum Hardy pair on $|p| \ge 1$ with a small Fermi ball $|p| \le k_0 \ll 1$ to beat $P(a)$ near $a \to 2^-$. Proved that the boundary localization cost of the pair dominates the $O(k_0^3)$ cross-term gain, consistent with Theorem 2B ($\lim_{a \to 2^-} A(a)/P(a) = 1$).

3. **Breakthrough 1 — Exact $a \to 0^+$ Limit (Theorem 1)**
   - Extended Visconti's critical ($s = d/2$) lower-bound pipeline to the supercritical exponent $b = 3 + a$ with constants **uniform as $a \to 0^+$**:
     - Computed exact supercritical Fefferman–de la Llave constant $c_b^{-1} = \frac{4 \cdot 2^b \pi}{b(b+1)(b+3)}$.
     - Proved uniform supercritical electrostatic and smearing inequalities (eliminating all $1/a$ blowups in error terms via exact Hölder/Young interpolation exponents $\theta_1 = \frac{3}{3+a}$, $q = \frac{6+a}{3+a}$, $\theta_2 = \frac{9}{(3+a)^2}$, Young pair $(\frac{3}{3+a}, \frac{a}{3+a})$ — caught an initial typo $6/(6+a)$ via SymPy verification and corrected it to $\frac{3}{3+a}$).
     - Combined a sharp $\kappa = 1$ symmetric split of $\widetilde D_b(\bar\rho)$ with Visconti Prop. 5 ($c_{3, 3/2}^{\mathrm{TF}} = 3\pi^2$), generalized Corollary 10, and Lévy–Leblond parameter $L = \lfloor a^{1/2} N \rfloor$ ($N \to \infty$ first, then $a \to 0^+$) to prove $\lim_{a \to 0^+} A(a)/a = 3\pi/2 = \lim_{a \to 0^+} F(a)/a$.

4. **Breakthrough 2 — Uniform $s \in [9/4, 5/2]$ Second-Nearest-Neighbor Inequality & Exact $a \to 2^-$ Limit (Theorems 2A & 2B)**
   - Established the 3-body 6D Hardy inequality with uniform prefactor $6^s / H_6(2s)$ on $[3/2, 5/2]$ (caught and fixed an initial mental slip on $H_6(5)$ using SymPy: exact value $\frac{441}{8}(\Gamma(3/4)/\Gamma(1/4))^2 \approx 6.297295 > 0$).
   - Built a self-contained uniform cutoff lemma on $B_1$ for $s \in [9/4, 5/2]$ via $\|u\|_{\dot H^{9/4}(B_1)}^2 \le C_* \|u\|_{\dot H^s(B_1)}^2$ and Young's inequality (giving both the $(1+\varepsilon)$ sharp cutoff bound and uniform $L^2$ Ehrling bound without relying on external constants near the integer $s = 2$).
   - Proved Theorem 2A via an $S_3$-symmetric 3-body local exchange-hole cutoff on vertex-disjoint clustered nuclear pairs, 2nd-order Voronoi cells + Lieb–Thirring, and $\binom{N}{\lfloor N/2 \rfloor}$ subset averaging (with verified probability $\ge 5/48 > 1/10$ for $N \ge 12$).
   - Replaced an earlier unsuccessful logarithmic-cutoff IMS attempt with a commutator-free Regional Two-Body Odd Hardy Lemma on $B_1 \times B_1$ (proved cleanly by contradiction, Rellich–Kondrachov compactness, Fatou's lemma, and smooth antisymmetric approximation $\psi_m$), combined with ball-averaging superadditivity and a multiplicity-$\le 2$ volume-packing bound on non-tight pairs to prove $\lim_{a \to 2^-} A(a)/P(a) = 1$.

5. **Breakthrough 3 — Whole-Space Spinless BCS Principle, Cooper Instability, and Closed-Form Rational Interval Certification (Theorems 3A, 3B, 3C)**
   - Derived the rigorous whole-space spinless BCS variational upper bound $A(a) \le Q_{\mathrm{BCS}}(n, \alpha)$ via thermal Bogoliubov quasifree density matrices on smooth box-enveloped orthonormal orbitals; verified Wick's theorem symbolically and numerically on an 8-mode (256-state) Fock space to $< 10^{-14}$.
   - Caught and eliminated early numerical artifacts in exploratory BCS scripts (coarse log-grid quadrature spikes and float64 underflow in $n = \frac{1}{2}(1 - \xi/E)$).
   - Proved Theorem 3B (universal $p$-wave Cooper instability $A(a) < F(a)$ on all $(0, 2)$) analytically via $G_1(1, 1; a) = \frac{2^{a+1} a}{(a+2)(a+4)} > 0$ and the Cooper logarithm $(\ln(1/\delta))^2 \gg \ln(1/\delta)$.
   - Derived exact elementary closed-form radial shell kernels $B_0(r, 1; a)$ and $B_1(r, 1; a)$ (verified identically by symbolic mixed differentiation and 3D Monte Carlo) and exact $\ell = 2$ Bochner Hardy bound $H_7(3+a)$.
   - Optimized 32-shell rational Pythagorean parameters (`t_k = tan psi_k` to preserve tail precision with exact `Fraction` arithmetic; computed shell matrices in 30-digit `mpmath` after catching float64 subtraction noise at $R = 250$).
   - Certified $A(a) \le Q_{\mathrm{cert}}(a) < \min(P(a), F(a))$ across the closed band $[0.74854895, 0.748615]$ in 50-digit `mpmath.iv` adaptive rational bisection (169 cells), plus an independent zero-$V_2$ pure-radial chiral $e^{i\phi}$ certificate on $[0.74854895, 0.74859]$ (128 cells) and negative controls at $a = 0.74865$ and $a = 1.0$.

6. **Final Verification & Hygiene Audit**
   - Executed `python3 -I verify_all.py` cleanly with exit code 0 and saved exact stdout to `verification_output.txt`.
   - Audited all deliverables for zero leaks and complete honesty regarding remaining open interior questions.

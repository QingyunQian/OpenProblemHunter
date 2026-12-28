# Research and Verification Log — PC-003704

1. **Primary source audit (`arXiv:2601.22145`, `arXiv:2412.09610`, `arXiv:2303.08839`):**
   - Extracted exact once-subtracted Mandelstam representation, Mandelstam double-spectral equation, single-discontinuity dispersion relation, spin-$J$ unitarity, and 2PRR inelasticity formulas.
   - Re-derived the exact $J = 0$ projection $16\pi f_0(s)$ from scratch, identified minor typos in Appendix A Eq. (A.5) and a missing Jacobian $2/(s-4)$ in Eq. (2.18) of `arXiv:2601.22145`, and verified the corrected projection numerically to $10^{-12}$.

2. **Model 0 ($\rho(s, t) \equiv 0$) benchmark:**
   - Implemented composite Gauss–Legendre spectral principal-value quadrature with exact barycentric panel differentiation (`PV` error $3.9 \times 10^{-12}$ on $[4, 10^{16}]$) and phase-shift pseudo-arclength Newton continuation.
   - Proved $f_0(\infty) = 0$ and the exact positive sum rule $c_0 = 48\int_4^\infty ds'\,\frac{\operatorname{Im} f_0(s')}{s'-s_0}$.
   - Verified cutoff-independent saddle-node termination (Point B) across $\Lambda \in \{10^4, 10^6, 10^8, 10^{12}, 10^{16}\}$ at $c_0^{\max,(0)} = 75.9155\pi$ ($c_0^{\max,(0)}/(32\pi) = 2.37236$), $c_2/(32\pi) = 0.05000$, $\sigma_{\min}(J_S) \to 0$.

3. **Analytical proof of Theorem 1 (Full 2PRR transparency without positivity of $\rho_{\mathrm{el}}$):**
   - Observed numerically that $\min \rho_{\mathrm{el}} < 0$ already at $c_0 = 40\pi$, ruling out any proof relying on positivity of $\rho_{\mathrm{el}}$.
   - Proved that once-subtracted convergence suppresses all fixed-$t'$ Regge contributions by $O((\ln s)/s)$ in $\Psi_\pm(u)$, $L_{\mathrm{LHC}}(\infty)$, and $\eta_J^{\mathrm{2PRR}}(\infty)$ for every fixed even $J \ge 0$, avoiding any fixed-$t'$ contamination in the scaling limit.
   - Proved $\int_0^\infty \frac{du}{u}|\Phi(u)| < \infty$ and $\Psi_\pm(\infty) = 0$ from the UV asymptotic area $\sim \ln u$ of the scale-invariant Mandelstam equation.
   - Derived the exact symmetrized kernel identity $K(u) + u^{-2}K(1/u) = 3[\frac{1}{u} - \ln(1+\frac{1}{u}) - \frac{\ln(1+u)}{u^2}]$ and exact cancellation $p(u) + u^{-2}p(1/u) \equiv 1/u$, forcing $\int_0^\infty \frac{du}{u}\Phi(u) = 0$.
   - Applied the Legendre-$Q$ addition theorem (including $J = 0$) to the scale-invariant Mandelstam equation and summed over all even $J \ge 0$ via Heine's identity and Lebesgue's Dominated Convergence Theorem, yielding $\sum_{J\text{ even}}(2J+1)[\frac{1}{2}|\widehat{f}_J^{\mathrm{FG}}|^2 + \frac{1}{2}\eta_J^{\mathrm{2PRR}}(\infty)] = \frac{3}{16\pi^2}\int_0^\infty \frac{du}{u}\Phi(u) = 0$, hence $f_0(\infty) = 0$ and $S_J(\infty) = 1$ for all even $J \ge 0$.

4. **High-precision full 2PRR numerical continuation, continuum extrapolation, and Theorem 2:**
   - Built a singularity-free rapidity-triangle Mandelstam + spectral PV + phase-shift Newton + Anderson-accelerated solver (`res <= 2e-9`, $s$-wave unitarity $< 10^{-12}$), with both hard UV cutoff $\Lambda \in [10^4, 10^{20}]$ and a cutoff-free infinite-interval analytic RG-tail mode.
   - Reproduced `arXiv:2601.22145` benchmarks ($c_2(28\pi) = 0.75262869$) and demonstrated cutoff-independent continuation above $44\pi$ ($46\pi, 48\pi, 50\pi, 52\pi, 53\pi$) matching to $6\text{--}8$ digits across $\Lambda \in [10^8, 10^{20}]$ and the infinite RG tail, with exact 1-loop RG slope $d(1/\operatorname{Re} f_0)/d\ln s = 0.4743$ vs $3/(2\pi) = 0.4775$ at $53\pi$.
   - Five-level grid refinement (`n_gl = 6..14`, `M_q = 10..20`) converged geometrically to $c_0^{\max} = (53.2599 \pm 0.0008)\pi$ ($c_0^{\max}/(32\pi) = 1.66437 \pm 0.00003$), $\kappa = 0.013938 \pm 0.000002$, and $K = 2\pi/(3\kappa) = 150.26 \pm 0.02$.
   - Confirmed strictly non-singular IR Jacobian at $c_0^{\max}$ ($\sigma_{\min}(J_S) = 0.05355 > 0$), supercritical zero crossings and repulsive RG flow for $c_0 > c_0^{\max}$, exact $O(1/\ln\Lambda)$ Landau-pole cutoff scaling $c_0^{\mathrm{cut}}(\Lambda) \to c_0^{\max}$, Froissart–Gribov elastic unitarity in $4 < s < 16$ ($J = 2..10$), and direct Heine sum checks.

5. **Final verification and packaging:**
   - Executed `verify_all.py` end-to-end (`ALL VERIFICATION CHECKS PASSED`), archived stdout to `verification_output.txt`, exported the full redacted live session trajectory from `transcript.jsonl`, verified `SHA256SUMS` and `scripts/check_repo.py` (`ALL CHECKS PASSED`), and passed a strict zero-leak audit.

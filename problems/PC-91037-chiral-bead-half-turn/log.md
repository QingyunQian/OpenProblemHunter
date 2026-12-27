# Research & Verification Log — PC-91037

## Summary
- **Problem:** Physics Commons PC-91037 (GitHub issue `#9252`: "Can half-turn symmetry maximize chiral torque on four dilute beads in a molecular gas?")
- **Verdict:** **YES** — $\lim_{a \downarrow 0} M_2(a)/M(a) = 1$, proved via $K = K_2$ (every global maximizer satisfies both $t + u = 1$ and $|p| = |q|$).
- **Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)

## Chronological Log

1. **Problem audit and physical reduction check:**
   - Inspected Physics Commons issue `#9252` and the reference repository `DelicateNorman/chiral-bead-torque` (pinned commit `2d9596f44cb740def1f6accb6681845f36260fd5`).
   - Independently verified all steps of the physical reduction from the four-bead diffuse-reflection model to the four-dimensional disk-shadow optimization problem ($M(a) = \frac{a^4}{9\pi}(K + O(a))$, $M_2(a) = \frac{a^4}{9\pi}(K_2 + O(a))$): path-reversal reciprocity, uniform $O(a^6)$ multi-hit and visibility/escape bounds, $-\frac{1}{9\pi}$ two-hit prefactor, double-shadow inclusion–exclusion, unique diameter-pair selection, uniform $O(a^5)$ projection/boundary errors, and attainment.
   - Noted partial submission `#10386` (proving axial symmetry $t + u = 1$ only, leaving $|p| = |q|$ and $\lim M_2/M = 1$ open); designed a fully self-contained proof resolving both symmetries independently.

2. **Numerical exploration and discovery of symmetry-rigidity mechanisms:**
   - High-precision optimization in 5D confirmed that the global maximum of $F(t, u, P, Q, \chi)$ lies on the half-turn symmetric locus $t + u = 1$, $P = Q$ near $t^* \approx 0.30873$, $P^* = Q^* \approx 0.95699$, $\chi^* \approx 1.53693$ with $K_2 \approx 0.096800$.
   - Identified two complementary global rigidity mechanisms:
     1. **Axial symmetry ($t + u = 1$):** Since $t = 1 - u < u - t$ on the entire active set, $\min(t, u-t, 1-u) = t_0 - |\delta|$ has a sharp first-order negative V-cusp at $\delta = (t+u-1)/2 = 0$, while $\partial_\delta \mathcal{J}$ is smooth, singularity-free (the $\sin\Phi$ factor cancels $\arccos'$), and vanishes identically at $\delta = 0$.
     2. **Transverse radius symmetry ($P = Q$):** Rejected an early Fourier quadratic-form hypothesis $\mathcal{J}(P,P)+\mathcal{J}(Q,Q) \ge 2\mathcal{J}(P,Q)$ (false even at the peak since $\partial_{PQ}^2 \mathcal{J} \approx -0.042 < 0$). Instead proved **strict midpoint concavity** in $\rho = (P-Q)/2$: at the peak, $\partial_P^2 \mathcal{J} \approx -1.933$ and $\partial_\rho^2 \mathcal{J} = \partial_P^2 \mathcal{J} + \partial_Q^2 \mathcal{J} - 2\partial_{PQ}^2 \mathcal{J} \approx -3.781 < 0$.

3. **Exact Reynolds transport and interval-arithmetic certification:**
   - Implemented an IEEE-754 outward-rounded vectorized interval engine (`IV`) with 64-ulp transcendental inflation, runtime self-tested on 1,300+ points against 50-digit `mpmath`.
   - Derived exact closed-form capped angular envelope $F_{\text{cap}}(g, v; M)$ and exact deficit subtraction $D_{\text{cap}}(\Phi, M) \ge 0$ (Certificates 0–2).
   - Derived the signed $(r,s) \leftrightarrow (s,r)$ paired cancellation formula for $\partial_\delta \mathcal{J}$ with exact $\delta$-factorization and $\arccos$ Lipschitz lemma $|\arccos x - \arccos y| \le \arccos(1 - |x-y|)$ (Certificate 3).
   - Caught and corrected an interval-clipping bug where $U_{\text{hi}} = \min(A+B, 2\pi-A-B)$ could exceed $\pi$ on straddling cells; added `.min(pi)` everywhere plus an explicit runtime peak sanity assertion (`pk_ub >= 0.09680`) in Certificate 4.
   - Proved $\Psi(w) \equiv 0$ on $|w| = 1$, giving zero-boundary-term Reynolds transport formulas for $\Delta^3 \partial_P^2 \mathcal{J} = I_{\text{bulk}} + I_{B_1} + I_{B_2}$ and $\Delta^3 \partial_{PQ}^2 \mathcal{J}$, verified $C^2$ regularity across $P = 1$, added exact `out_B2` disjointness exclusion for $w \approx 0$ cells, and introduced fixed-float-grid exact separable trigonometric interior cell integrals with adaptive $3\times 3$ boundary refinement to eliminate parameter-induced endpoint bloat (Certificate 5).

4. **Independent cross-checks and packaging:**
   - Cross-checked the rational trial lower bound via direct 4D Monte Carlo integration of $\mathcal{J}$ on $\mathbb{D}^2$, and cross-checked the exact $\partial_\delta \mathcal{J}$, $\partial_P^2 \mathcal{J}$, and $\partial_{PQ}^2 \mathcal{J}$ formulas against floating-point central finite differences at symmetric, asymmetric ($P \neq Q$), and $P > 1$ test points.
   - Executed `verify_all.py` single-threaded, recorded `verification_output.txt`, generated `SHA256SUMS`, and verified repository integrity and zero-leak compliance.

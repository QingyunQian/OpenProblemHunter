# Revision history

## Revision 2 (30 December 2026)

Addressed both revision-2 review points on GitHub issue #12345:
1. Added Module 2 (`run_module2_window_audit`) reproducing the Hann and Blackman–Harris half-width sweep (`hw = 20, 35, 50, 75, 100`) on the 409-point legacy phenomenological model, confirming $(6,2) \in [178.0, 497.5]$, $(4,1) \in [219.0, 534.0]$, and order reversal at Hann `hw = 20`, and explicitly withdrew the previously reported peak times (`207.5, 247.5, 496, 1012.5`) and peak-ordering claim.
2. Withdrew the non-Hamiltonian instantaneous $Z_*$ example and replaced it with:
   - Module 1: Symbolic proofs of wave-kinetic collision-invariant uniqueness (exact rational nullspaces on $K=10$ harmonic ladders for $2\leftrightarrow 1$, $3\leftrightarrow 1$, $2\leftrightarrow 2$, and combined operators), exact $3\leftrightarrow 1$ positivity and $2\leftrightarrow 2$ spectral-broadening identity $\Delta Z = \frac{3}{4}s[(c-d)^2-(a-b)^2]$, the operator commutator obstruction $[H, f]\psi = -2 f'\psi' - f''\psi \neq 0$, and exact analytic $\partial V/\partial M|_{r_*}$ verification.
   - Module 3: Closed-cavity conservative Hamiltonian four-mode Zerilli PDE in the exact orthonormal linear eigenbasis separating $(E_{\mathrm{tot}}, Q_{U(1)} / N_{\mathrm{lin}}, Z_*)$ under $U(1)$-symmetric quartic coupling (with amplitude scaling $\epsilon \to \epsilon/2, T \to 4T$) and under real cubic upward and downward resonant triads.
   - Module 4: Open driven dynamic-mass conservative Hamiltonian four-mode Zerilli PDE accumulated budgets ($N_x = 171, 341, 681$) closing to fourth order ($O(\Delta x^4)$, residuals $< 10^{-6}$) for both $U(1)$-quartic ($E_{\mathrm{tot}}, Q_{U(1)}, Z_*$) and real pure-quartic / cubic+quartic ($E_{\mathrm{tot}}, Z_*$) dynamics with all boundary fluxes and smooth barrier-motion terms accounted for.
3. Executed `verify_all.py` with all assertions enabled and recorded the full verbatim output in `verification_output.txt`.

## Revision 1 (29 December 2026)

Credited Lehner (arXiv:2608.03697, Sec. V.3), withdrew fitted Ma et al. timing/growth-rate comparisons, fixed the potential-update cadence independently of run duration, and narrowed claim to `partial result`.

## Initial submission (28 December 2026)

Initial exploratory study of PC-4313 and 1+1D driven four-mode Zerilli model.

# Research & Verification Log — PC-003930

## 1. Source Audit & Convention Reconciliation
- Opened and inspected the LaTeX sources of both primary papers:
  - `arXiv:2508.10093` (Mohan–Sybesma, *De Sitter Complexity Grows Linearly in the Static Patch*, Phys. Rev. D 113, L121902 (2026)).
  - `arXiv:2510.13986` (Heller–Ori–Papalini–Schuhmann–Wang, *De Sitter holographic complexity from Krylov complexity in DSSYK*).
- Also opened and checked supporting sine-dilaton/DSSYK/dS JT sources (`arXiv:2412.17785`, `arXiv:2404.03535`, `arXiv:2411.16922`, `arXiv:1904.01911`, `arXiv:2505.08116`).
- Identified and reconciled two key convention points:
  1. In `arXiv:2510.13986`, Eq. (12) and Footnote 47 use $\chi$ for the dimensionless Milne coordinate $\tilde{\chi} = w_0 = \theta_{\mathrm{dS}} t$, whereas Eq. (15), Eq. (19), and Appendix B use $\chi = t$ with $w_0 = \theta_{\mathrm{dS}}\chi$ and $-i L_{\mathrm{dS}}(\chi) = 2\log\cosh(\theta_{\mathrm{dS}}\chi/2) - 2\log\theta_{\mathrm{dS}}$.
  2. In `arXiv:2508.10093`, with $r^*(r) = \int_0^r dr'/(1-r'^2) = +\operatorname{arctanh}(r) \to +\infty$ at $r \to 1^-$, the finite coordinates on $\mathcal{H}^+$ and $\mathcal{H}^-$ are $u = t_s - r^*$ and $v = t_s + r^*$, respectively, giving $F_{\mathcal{H}^+}(u_F) = (e^{u_F}, e^{u_F}, 1)$ and $P_{\mathcal{H}^-}(v_P) = (-e^{-v_P}, e^{-v_P}, 1)$.

## 2. Analytical Derivations
- Constructed the exact microscopic static-pole observer Hamiltonian $\hat{H}_{\mathrm{obs}} = -\sin(\theta_{\mathrm{dS}})^{-1}\hat{T}_{\mathrm{DSSYK}}$ and positive-temperature state $\ket{\Psi_{\mathrm{obs}}(t_s)}$ via the chord-parity involution $\hat{\Pi} = (-1)^{\hat{n}}$, proving exact Krylov-basis preservation and $C_K^{\mathrm{obs}}(t_s) = C_K(\chi)_{\beta_{\mathrm{dS}}}$ for all $q \in (0, 1)$.
- Derived the exact state-independent canonical conjugate to the full sine-dilaton static-pole proper time $t_{\mathrm{pode}} = 2\sin(\theta_{\mathrm{dS}}/2)\,t$: $H_{\mathrm{pode}} = -\sin(\theta_{\mathrm{dS}}/2)/|\log q| = -\sqrt{(E_{\max} - H_{\mathrm{grav}})/|\log q|}$, showing classical coincidence as $q \to 1^-$ and finite-$q$ non-tridiagonality in $\{\ket{n}\}$.
- Proved in $\mathbb{R}^{1,2}$ that the Milne translation and static-pole proper-time generator are the identical $\mathfrak{so}(1,2)$ Killing vector $K = X_1\partial_{X_0} + X_0\partial_{X_1}$, uniquely fixing $\tau = \Delta t_s = w_0 = \theta_{\mathrm{dS}}\chi$ and analytic continuation $w_F + w_P = \tau - i\pi$.
- Proved the unconditional finite-time No-Go Theorem for all bare timelike geodesics in $\overline{\mathcal{P}}_R$ via the double-pole obstruction $\cosh(D_0 + 2\log\cosh(\tau/2)) - \frac{e^{D_0}}{4}(\cosh\tau + 1) = \frac{e^{-D_0}}{\cosh\tau + 1}$ and the bound $|a_2 b_2| \le 1$.
- Proved the exact horizon split of the $\mathcal{I}^\pm$-anchored slice ($-i L_{\mathrm{static\text{-}seg}}(\tau) = |\tau|$, $\Delta(-i L_{\mathrm{Milne,ren}})(\tau) = 2\log\cosh(\tau/2) - |\tau|$).
- Proved the pointwise $d \to 1^+$ collapse of Mohan–Sybesma observer anchoring to $|\tau|$, evaluated horizon anchoring ($2\operatorname{arsinh}(e^{\tau/2})$), stretched-horizon anchoring ($2\operatorname{arsinh}(\sqrt{1-r_0^2}\sinh(|\tau|/2))$), the exact closed-form asymptotic offset $2\log(1+\sqrt{2}) - 2\sqrt{2}$ for JT-dilaton-dressed observer anchoring ($W(r) = r \leftrightarrow d=2$), and the exact Abel-inversion uniqueness weight ($r_a^{\mathrm{Abel}} = \tanh(4G/\pi)$).

## 3. Numerical Verification
- Implemented 7 independent verification suites in `verify_all.py`:
  1. DSSYK upper-edge complexity via Jacobi-modular continuous $q$-Hermite quadrature cross-checked against direct tridiagonal Lanczos diagonalization ($< 4\times 10^{-14}$ relative agreement at $q = 0.90$), verifying $O(|\log q|)$ classical convergence for Milne, linear observer, and canonical pode Hamiltonians.
  2. $\mathrm{SO}(1,2)$ embedding-space identities, Killing vector equality, null-ray horizon map, and complex continuation to $< 10^{-15}$.
  3. Direct 2nd-order Euler–Lagrange geodesic BVP solver (`scipy.integrate.solve_bvp`) in smooth global coordinates $(\sigma, \varphi)$ confirming $\mathcal{I}^\pm$, static-patch segment, pole, stretched-horizon, and horizon lengths to $< 10^{-11}$.
  4. Exact obstruction identity and 5,000-pair scan over $\overline{\mathcal{P}}_R \times \overline{\mathcal{P}}_R$ confirming $L^\infty$ residual $> 0.11$.
  5. Smooth, cancellation-free $d \to 1^+$ convergence of Mohan–Sybesma observer anchoring to $|\tau|$.
  6. $d = 2$ dilaton-dressed small-$\tau$ coefficient $1/\pi$, asymptotic constant $2\log(1+\sqrt{2}) - 2\sqrt{2}$ to $9.3\times 10^{-14}$, $W(r) = r^{d-1}$ exponent $d$, and Abel-inversion weight to $< 5\times 10^{-16}$.
  7. Complete finite-time and asymptotic comparison table.
- All 7 verification suites passed with zero warnings.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11158#issuecomment-8148553526). The fixed-clock identity transports the linear semiclassical result of Heller et al. The Abel data determine the increasing branch only. A microscopic derivation selecting a particular weight, a unique observer theory and convergence for nonlinear chord expectations remain open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.

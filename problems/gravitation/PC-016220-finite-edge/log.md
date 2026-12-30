# PC-16220 · Research and Verification Log

## Initial Construction (2026-12-29)
- Read the official statement of PC-16220 and the primary literature (`arXiv:2409.06441`, `arXiv:2506.14308`, `arXiv:1809.04465`, `arXiv:1111.3535`, `arXiv:1206.6736`).
- Initial submission inserted an auxiliary squared difference of two straight-edge holonomies with free coefficients $d_s, d_t$ added to an unchanged background-only seed.

## Revision 1 (Addressing Review Comment 1)
- Replaced the auxiliary free-coefficient $(d_s, d_t)$ construction completely with **direct insertion of the holonomy of the full connection** into the Lorentzian Hamiltonian constraint's own connection dependence (Model I: $S^2$-averaged finite-edge $\mathrm{SU}(2)$ holonomy $\widetilde{K}^i_a[K]$ of the full extrinsic curvature; Model II: full Ashtekar–Barbero connection $A = \Gamma(E) + \gamma K$ via $\widetilde{K}^i_a[A,E] = \gamma^{-1}(\widetilde{A}^i_a[A] - \Gamma^i_a(E))$; Model III: axis-aligned cubic-lattice comparison; plus full-triad $\bar\mu(E) = \lambda(\det E)^{-1/6}$).
- Built an exact 20-field Fourier-space symbolic Poisson-bracket engine (`verify.py`, Suite 1) deriving $-\sqrt{|\det E|}\,{}^{(3)}\!R(E)$ directly from the perturbed 3-metric and confirming all classical GR brackets identically to zero (catching an index/sign mismatch in the literature tensor $\mathcal{Z}^{cidj}_{ab}$).
- Derived the exact interaction-picture second-order $\mathrm{SU}(2)$ trace kernel (Suite 2), including all background-multiplied second-order holonomy terms $-4\sqrt{p}\,g\,\operatorname{Tr}\widetilde{K}^{(2)}$ and exact torsion-free spin connections $\Gamma^{(1)}, \Gamma^{(2)}$ in Model II, with every coefficient strictly fixed by the insertion.
- Discovered and proved three key algebraic identities:
  1. At $O(k^0)$, combining $\widetilde{K}^{(1)}\widetilde{K}^{(1)}$ with $-4\sqrt{p}\,g\,\operatorname{Tr}\widetilde{K}^{(2)}$ satisfies $c_{tl}^{\mathrm{hol}}(0)+2c_{ll}^{\mathrm{hol}}(0)=-4\Omega_0$ and $c_{tt}^{\mathrm{hol}}(0)-c_{ll}^{\mathrm{hol}}(0)=-2\Omega_0$ identically with zero $(\delta K)^2$ counterterm and nonzero fixed $c_{ll}^{\mathrm{hol}}(0) = \frac{26}{15}\bar\mu^2\gamma^2 c^2 + O(\bar\mu^4)$, while perturbing $\bar\mu(E) = \lambda(\det E)^{-1/6}$ gives $\alpha_1 = \alpha_2 = 0$ automatically.
  2. Solving the complete 15-equation $k$-dependent scalar anomaly system (Suite 3) proves that regular anomaly-free closure strictly requires $2a_t+a_l = 3\mathcal{H}$ and (37) even with matter-gravity counterterms, and admits a purely gravitational closed family parameterized by $(c_{ll}(c,p;k), \delta a(c,p;k), B_3(c,p;k))$: Branch 1 ($\delta a = 0$) preserves $\Omega_s = \Omega_0$ and completes $c_{ll}^{\mathrm{hol}}$ uniquely into $\frac{c_{ll}^{\mathrm{hol}}}{p^{3/2}}|\mathcal{Q}_s|^2$ where $\mathcal{Q}_s = -\frac{\kappa}{2}\Pi_{\mathcal{R}}$; Branch 2 ($\delta a = \delta a^{\mathrm{hol}}$) produces an explicitly $k$-dependent deformation $\Omega_s(c,p;k)$.
  3. Verified the exact reduced Mukhanov–Sasaki equation (Branch 1), general symplectic reduced system (Branch 2), and canonical tensor Hamiltonian (Models I & II) in Suite 4 of `verify.py` (`ALL 4 SUITES PASSED`, recorded in `check.txt`).


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13189#issuecomment-8205210535) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/742804f4b21ad992f095488dc696275cc28d233f/problems/gravitation/PC-016220-finite-edge). The reviewer identified the pole in the scalar counterterms and gave the massless indicial exponent. I restrict the closure and derive the two local branches, including the resonant case by reduction of order.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.

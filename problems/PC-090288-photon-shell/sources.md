# Sources Used for PC-90288

Every source listed below was directly opened and verified during the preparation of this solution:

1. **Physics Commons `#2741` (`PC-90288` problem proposal by Liang Yan)**:
   - URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/2741
   - Used for the exact problem statement, $G = c = 1$ Hawking mass definition $m_n(r) = M_0 + 4\pi \int_{2M_0}^r s^2 \rho_n(s)\, ds$, shell-region compactness definition $\Gamma_{\mathrm{shell},n} = \sup_{r \ge R_{0,n}} 2m_n(r)/r$, regularity requirements, and double-limit conditions $R_{0,n}/M_0 \to 3^+$ and $\Gamma_{\mathrm{shell},n} \to 2/3$.

2. **Physics Commons `#2829` (earlier accepted partial-credit submission by Qingyun Qian)**:
   - URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/2829
   - Used for the $C^\infty$ thin-shell rescaling $\phi(t) = e^{-1/t}$ and the limiting first integral $3u + (1+Y)/u = 3U + 1/U$ (which we independently re-derive, prove completely including stress conservation / Bianchi identity / double-photon-sphere barrier confinement / verbatim `#2741` alignment, and extend to a constructive quantitative two-parameter open-wedge theorem for Andréasson's polytropic ansatz with rigorous interval-ODE certification).

3. **Håkan Andréasson (2021)**, *Existence of Steady States of the Massless Einstein–Vlasov System Surrounding a Schwarzschild Black Hole*, Annales Henri Poincaré 22, 4271–4297:
   - URL: https://arxiv.org/abs/2102.08170 (DOI: `10.1007/s00023-021-01104-6`)
   - Directly opened PDF; used for the static spherical massless Einstein–Vlasov framework, polytropic ansatz Eq. (2.9) $\Phi(E, L) = (E_0 - E)_+^k (L - L_0)_+^l$, compactness ratio Eq. (2.10), exterior Schwarzschild vacuum gluing mechanism (p. 5), Remark 2.1 and Section 5.1 (numerical near-photon-sphere shells with $\Gamma$ slightly above $2/3$), Remark 3.6 (asymptotic-flatness rescaling $\tilde{\mu}(r) = \mu(r) - \mu(\infty)$), and Theorems 3.5 & 3.10 (rigorous far-shell existence with $\Gamma \to 8/9$ as $R_0 \to \infty$).

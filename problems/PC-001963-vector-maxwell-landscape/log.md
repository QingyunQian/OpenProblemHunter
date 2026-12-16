# Research Log — PC-001963 (3D Vector Maxwell Localization Landscape)

## 1. Primary Literature Synthesis
- Opened and analyzed **Grynko & Förstner (arXiv:2605.25098v2)**: full-wave 3D DGTD simulations of dense irregular dielectric grains ($n=3, \varepsilon=9, \rho=0.44$, periodic in $X,Y$, open in $Z$) showing late-time Anderson localization in $kr \simeq 0.62\text{–}0.78$ with compact modal domains separated by persistent low-intensity valleys. Explicitly motivates a vector, polarization-dependent localization landscape constructed directly from $\varepsilon(\mathbf{r})$.
- Opened and analyzed **Dal Negro & Sundar (arXiv:2610.13413v4)**: Feinberg–Zee hermitization (`Gram`, `Spec`, `Herm`), Cauchy–Schwarz LDOS envelopes, and non-normal pointwise bound $|\hat{v}_n(j)|^2 \le (|\lambda_n - z|^2 + \eta^2)Y_{jj}(z,\eta)$ — strictly limited to discrete point electric-dipole Green's matrices $G_{ij}$, leaving continuum 3D Maxwell for finite high-contrast grains open.

## 2. Eliminated Dead Ends & Key Breakthroughs
1. **Why zero-frequency Filoche–Mayboroda fails**: Optical localization in dense dielectric media occurs at finite frequency $k_0 r \sim 0.6\text{–}1.0$ inside the continuous/quasinormal spectrum, not at $k_0 = 0$; furthermore $\nabla\times\nabla\times$ has the infinite-dimensional kernel $\nabla H_0^1(\Omega)$.
2. **Why standard positive grad-div penalty $+s\mathcal{G}_\varepsilon$ ($s>0$) fails**: Positive stabilization shifts unphysical longitudinal modes onto the positive axis $+s\mu_m > 0$, directly colliding with physical transverse resonances near $k_0^2 > 0$ and creating false landscape basins.
3. **Breakthrough 1 — Anti-signed elliptic operator $\mathcal{W}_{-\sigma}(k_0)$ ($\sigma > 0$)**:
   - Defining $\mathcal{G}_\varepsilon = \mathcal{J}_\varepsilon\mathcal{J}_\varepsilon^*$ via $\mathcal{J}_\varepsilon\psi = \varepsilon^{1/2}\nabla\psi$ on $H_0^1(\Omega) \subset L^2(\Omega,\varepsilon\,d^3r)$ avoids differentiating discontinuous $\varepsilon(\mathbf{r})$ and enforces exact physical interface continuity $\mathbf{D} = \varepsilon\mathbf{E} \in H(\mathrm{div};\Omega)$.
   - Exact orthogonality $\mathcal{A}_0\mathcal{G}_\varepsilon = 0$ and $\tilde{\mathcal{T}}_{\mathrm{rad}}(k_0)\mathcal{G}_\varepsilon = 0$ leaves all physical solenoidal modes invariant while confining all spurious longitudinal modes strictly to $(-\infty, -k_0^2 - \sigma\mu_1]$.
   - Squaring to the regularized Gramian $\mathcal{G}(k_0,\eta) = \mathcal{W}_{-\sigma}^\dagger\mathcal{W}_{-\sigma} + \eta^2 I$ yields a uniformly 4th-order elliptic operator ($2m = 4 > d = 3$), guaranteeing a finite $3\times 3$ Hermitian PSD polarization tensor $\mathbf{\Lambda}(\mathbf{r}; k_0, \eta)$ in 3D.
4. **Breakthrough 2 — Sharp Discontinuous-$\varepsilon$ 3D Maxwell Combes–Thomas Bound (Theorem 3)**:
   - Using symmetric Birman–Schwinger conjugation $Q = |\mathcal{W}_{-\sigma}^{\mathrm{bar}}|^{-1/2}$ on the exact form domain $\mathrm{Dom}(\mathcal{C}) \cap \mathrm{Dom}(\mathcal{J}_\varepsilon^*)$ eliminates all derivatives of $\varepsilon(\mathbf{r})$ and cancels $e^{\phi}e^{-\phi} \equiv 1$ pointwise inside both quadratic forms.
   - Exploiting pointwise orthogonality $P_{\perp\nabla\phi} \perp P_{\parallel\nabla\phi}$ between curl and divergence commutators sharpens the quadratic contraction bound to
     $$\Theta_\star(\alpha) = \frac{2\alpha\sqrt{c_{\varepsilon,\sigma}}}{\sqrt{\gamma_{\mathrm{bar}}}}\sqrt{1 + \frac{k_0^2}{\gamma_{\mathrm{bar}}}} + \frac{c_{\varepsilon,\sigma}\,\alpha^2}{\gamma_{\mathrm{bar}}}, \qquad c_{\varepsilon,\sigma} = \max(\varepsilon_{\min}^{-1}, \sigma),$$
     independent of $\varepsilon_{\max}/\varepsilon_{\min}$, optimized at $\sigma = 1/\varepsilon_{\min} = 1$, and reproducing the sharp WKB rate $\gamma_{\mathrm{bar}}/(2k_0)$ at high frequency.

## 3. Verification Milestones
- **Full-wave 3D benchmarks (`benchmark_3d_dense_slab.py`, 38.17 s, PASS)**:
  - Finite $4\times 4\times 4$ $\varepsilon=9$ grain: pure magnetic-dipole mode ($|p_E| = 1.19\times 10^{-16}$, $|m_H|/|p_E| = 8.59\times 10^{14}$, toroidal polarization alignment `0.999996`, midplane Spearman `0.9911`, Theorem 1 max ratio `0.6422 <= 1`) + pure quadrupole mode ($Q=62.41$).
  - Nonlinear Rayleigh–Bloch DtN multi-grain QNM ($Q=4624.5$, $\|\mathcal{G}_\varepsilon\tilde{\mathbf{E}}\|=4.77\times 10^{-14}$, real-probe $\delta_{\mathrm{res}} = 0.000568$).
  - $12\times 12\times 14$ dense granular open slab ($n=3, \rho=0.443$, $6{,}336$ DOFs): top QNM $Q=38.40$, Theorem 1 max ratio `0.6600 <= 1`, single-freq Spearman `0.8780` ($11.8\times$ contrast, core pol alignment `0.9799`), eigenvalue-free 5-freq window Spearman `0.8336` ($5.3\times$ contrast).
- **Standalone 160-bit pure-stdlib interval verifier (`verify_all.py`, 23.93 s, PASS)**:
  - Initial Stage 5 probe $k_0^2 = 3.5$ landed near a $2\times 2\times 4$ PEC eigenvalue ($3.1378$); relocated cleanly to the genuine photonic barrier gap midpoint $k_0^2 = 6.5$ (between $3.1378$ and $9.7663$) with 160-bit Cholesky-certified gap $\gamma_{\mathrm{bar}} \ge 3.25$, $\alpha_\star = 0.48305$, tilted invertibility $\sigma_{\min} > 1.62625 > 0$, and cross-slab Gramian attenuation $0.001628 \le 0.294199$.
  - All 5 stages passed with exit code `0` and zero third-party dependencies.

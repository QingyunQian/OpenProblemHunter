# What Drives the Surface-Stress Sign Change at a Polydisperse Hard-Sphere Interface?

**Problem**: PC-008139 (PC-8139)  
**Author**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)

---

## 1. Executive Summary

Along the equilibrium freezing line (cloud curve) of three-dimensional hard spheres with a Gaussian parent fluid diameter distribution $\mathcal{P}_f(\sigma; p)$ of mean $\bar\sigma = 1$ and polydispersity $p = \mathrm{std}(\sigma)/\bar\sigma$, direct-coexistence simulations by Castagnède, Filion, and Smallenburg (2025) revealed that the in-plane surface stress $f_{xx} = f_{yy}$ of the unstrained planar `(100)` (`FCC_a`) fluid–crystal interface switches sign from compressive ($f_{xx} < 0$) to tensile ($f_{xx} > 0$) between $p = 0.04$ and $p = 0.06$ (linearly interpolated crossing $p^*_{\mathrm{EDMC}} = 0.0439 \pm 0.0003$; first measured tensile point $p = 0.06$ with $\beta f_{xx}\bar\sigma^2 = +0.0952 \pm 0.0030$, rising from $-0.24 \pm 0.04$ at $p = 0$ and reaching $+0.4318 \pm 0.0108$ at $p = 0.14$).

Using the exact flat-interface Shuttleworth relation at zero strain,
$$f_{xx}(p) = \gamma_{100}(p) + \left.\frac{\partial\gamma_{100}}{\partial u_{xx}}\right|_{u=0}(p),$$
we determine $\gamma_{100}(p)$ and $\left.\partial\gamma_{100}/\partial u_{xx}\right|_{u=0}(p)$ separately across the sign change using **exact semi-grand-canonical thermodynamic theory** and **two completely independent first-principles computational methods**:

1. **Method 1 — 3D Multi-Component White Bear Mark II Tensorial Fundamental Measure Theory (FMT-DFT)** (`src/fmt3d_wb2_prim.cpp`): solves the full 3D `(100)` crystal–fluid slab with $M = 7$ Gauss–Hermite species across $p \in [0.00, 0.10]$ (including the density-crossing regime $\rho_c < \rho_f$ at $p = 0.10$), obtaining $\gamma_{100}^{\mathrm{FMT}}(p)$, $f_{xx}^{\mathrm{FMT}}(p)$, and $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0^{\mathrm{FMT}}(p)$ directly from the exact Noether anisotropic stress tensor with zero adjustable parameters.
2. **Method 2 — Direct 3D Semi-Grand-Canonical Hard-Sphere Mold Integration Monte Carlo** (`src/mold_sgc_mc.cpp`): measures $\gamma_{100}^{\mathrm{MC}}(p)$ directly at the exact Castagnède et al. (2025) coexistence pressures, lattice constants, and chemical-potential fields across $p \in [0.00, 0.14]$, and combines it with the published `FCC_a` surface stresses $f_{xx}^{\mathrm{EDMC}}(p)$ to extract $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0^{\mathrm{sim}}(p) = f_{xx}^{\mathrm{EDMC}}(p) - \gamma_{100}^{\mathrm{MC}}(p)$.

### Headline Quantitative Verdict

**The compressive-to-tensile sign change of $f_{xx}(p)$ is driven overwhelmingly ($\sim 95\text{--}100\%$) by the strain derivative $\left.\partial\gamma_{100}/\partial u_{xx}\right|_{u=0}(p)$ becoming much less negative, NOT by a rise in the unstrained interfacial free energy $\gamma_{100}(p)$.**

| Method / Protocol | Interval | $\Delta f_{xx}$ | $\Delta \gamma_{100}$ | Share from $\Delta \gamma_{100}$ | $\Delta(\partial\gamma_{100}/\partial u_{xx})|_0$ | Share from $\Delta(\partial\gamma/\partial u_{xx})|_0$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Method 1**: 3D WBII FMT-DFT (`Ncz=12`) | $p: 0.00 \to 0.06$ | $+0.5713$ | $-0.0203$ | **$-3.6\%$** | $+0.5916$ | **$+103.6\%$** |
| **Method 1**: 3D WBII FMT-DFT (`Ncz=12`) | $p: 0.00 \to 0.10$ | $+0.7025$ | $-0.0139$ | **$-2.0\%$** | $+0.7165$ | **$+102.0\%$** |
| **Method 2 (A)**: MC 3-radius fit (lattice-scaled $r_w^o$) | $p: 0.00 \to 0.06$ | $+0.335 \pm 0.040$ | $+0.017 \pm 0.017$ | **$+4.9\% \pm 5.0\%$** | $+0.319 \pm 0.043$ | **$+95.1\% \pm 5.0\%$** |
| **Method 2 (B)**: MC 58k-sweep $r_w=0.34$ + pooled slope | $p: 0.00 \to 0.06$ | $+0.335 \pm 0.040$ | $+0.004 \pm 0.015$ | **$+1.1\% \pm 4.4\%$** | $+0.331 \pm 0.043$ | **$+98.9\% \pm 4.4\%$** |
| **Method 2 (C)**: MC 3-radius fit (constant $r_w^o=0.315$) | $p: 0.00 \to 0.06$ | $+0.335 \pm 0.040$ | $+0.021 \pm 0.017$ | **$+6.2\% \pm 5.1\%$** | $+0.314 \pm 0.043$ | **$+93.8\% \pm 5.1\%$** |
| **Method 2 (D)**: MC raw unextrapolated 58k $r_w=0.34$ | $p: 0.00 \to 0.06$ | $+0.335 \pm 0.040$ | $+0.008 \pm 0.009$ | **$+2.4\% \pm 2.7\%$** | $+0.327 \pm 0.041$ | **$+97.6\% \pm 2.7\%$** |
| **Method 2 (A / B)**: Full freezing line | $p: 0.00 \to 0.14$ | $+0.672 \pm 0.041$ | $+0.026(17)$ / $+0.011(16)$ | **$+1.6\text{--}3.9\%$** | $+0.646(45)$ / $+0.661(44)$ | **$+96.1\text{--}98.4\%$** |

*All interfacial energies $\gamma_{100}$, stresses $f_{xx}$, and strain derivatives $\partial\gamma_{100}/\partial u_{xx}$ are reported in units of $k_B T/\bar\sigma^2$ (with $\beta = 1/(k_B T) = 1$ and $\bar\sigma = 1$). Uncertainties are $1\sigma$ standard errors unless explicitly noted.*

### Exact Microscopic & Thermodynamic Mechanism

We also resolve and sharpen the microscopic mechanism proposed in Castagnède et al. (2025):

1. **Exact Semi-Grand Envelope (Hellmann–Feynman) Theorem (Section 2.2)**: Contrary to the intuitive conjecture that *dynamic* strain-induced size adaptation ($\partial\rho^*(\mathbf{r},\sigma)/\partial u_{xx}$) softens $\left.\partial\gamma/\partial u_{xx}\right|_{u=0}$, stationarity of the semi-grand potential $\delta\Omega/\delta\rho(\mathbf{r},\sigma) = 0$ forces the linear response $\partial\rho^*/\partial u_{xx}$ to contribute **identically zero** to $\left.\partial\gamma/\partial u_{xx}\right|_{u=0}$ and $f_{xx}$. Dynamic size compliance enters strictly at *second order*, lowering the surface elastic modulus $\partial^2\gamma/\partial u_{xx}^2$ via a negative-semidefinite Schur complement (Le Chatelier softening).
2. **Crystal-Fractionation Coherency Mismatch + Fluid-Layering Smearing (Section 5)**: Because first-order surface stress is determined purely by the *static unstrained* equilibrium structure $\rho^*(\mathbf{r},\sigma; u=0)$, exact species-resolved and $z$-layer-resolved Noether decompositions pinpoint two cooperating static effects:
   - **Channel A — Built-in tensile coherency mismatch from crystal fractionation**: Bulk crystal fractionation selects larger spheres ($\bar\sigma_c(p) > \bar\sigma_f = 1$, growing from $1.0000$ to $1.0118$ at $p=0.06$ and $1.0335$ at $p=0.10$), dilating the equilibrium FCC lattice constant $a^*(p)$. Across the `(100)` interface, the local mean diameter $\langle\sigma\rangle(z)$ drops smoothly from $\bar\sigma_c(p)$ in the crystal core toward $1.000$ in the fluid while in-plane periodicity stays locked to $a^*(p)/\sqrt{2}$, placing the outer crystal surface layers under built-in in-plane tension $\varepsilon_{\mathrm{coh}}(z) \sim (\bar\sigma_c - \langle\sigma\rangle(z))/\bar\sigma_c > 0$. In 3D FMT-DFT, the outer crystal surface cell flips from compressive (`-0.084` at $p=0$) to strongly tensile (`+0.145` at $p=0.06$ and `+0.252` at $p=0.10$, a `$+0.337$` swing). In the species breakdown, large spheres ($\sigma > 1$) remain compressive at all $p$, whereas small spheres ($\sigma < 1$) and even the fluid-mean species ($\sigma = 1.000$) flip strongly tensile (`-0.059` at $p=0.02 \to +0.146$ at $p=0.06 \to +0.294$ at $p=0.10$) because $\sigma = 1.000$ becomes *undersized* relative to the dilated crystal lattice $a^*(p)$.
   - **Channel B — Polydisperse smearing of fluid-side commensurate layering**: In monodisperse hard spheres, sharp commensurate density layering of fluid spheres against the `(100)` crystal face produces a deep compressive stress peak (`-0.861` per interface in FMT-DFT). Polydisperse size diversity plus the wider crystal spacing $a^*(p)/\sqrt{2} > \bar\sigma_f$ disrupts this commensurate layering, relaxing the compressive fluid-layering peak from `-0.861` ($p=0$) to `-0.619` ($p=0.06$) and `-0.546` ($p=0.10$) (a `$+0.315$` upward shift).
3. **Why $\gamma_{100}(p)$ stays nearly flat (reconciliation with Auer & Frenkel 2001)**: Along the *equilibrium semi-grand freezing line*, the upward pressure tendency from rising $P^*(p)$ is nearly offset by (i) smooth interfacial size grading (lowering excess grand potential relative to a composition-frozen interface) and (ii) a shrinking crystal–fluid number-density contrast $\Delta\rho = \rho_c - \rho_f$ (which decreases from $+0.100$ at $p=0$ to $+0.049$ at $p=0.06$ and even crosses zero near $p \approx 0.095$). By contrast, Auer & Frenkel (2001) studied nucleation at high supersaturation under canonical (composition-constrained) conditions, where fractionation is suppressed and the effective interfacial free energy rises substantially with $p$.

---

## 2. Exact Semi-Grand Thermodynamic Framework

### 2.1 Conventions and Flat-Interface Shuttleworth Relation

Consider a periodic orthorhombic box $V = L_x L_y L_z$ containing a planar slab of unstrained FCC crystal oriented with its `(100)` (`FCC_a`) square plane perpendicular to $\hat z$, coexisting with its equilibrium polydisperse hard-sphere fluid across two identical interfaces of area $A = L_x L_y$. The system is held in the semi-grand canonical ensemble at fixed temperature $T$ ($\beta = 1/(k_B T) = 1$) and continuous chemical-potential field $\mu(\sigma)$ chosen so that the bulk parent fluid has Gaussian size distribution
$$\mathcal{P}_f(\sigma; p) = \frac{1}{\sqrt{2\pi}\,p\bar\sigma}\exp\!\left[-\frac{(\sigma - \bar\sigma)^2}{2p^2\bar\sigma^2}\right]$$
(normalized on the cutoff support), while the coexisting crystal freely fractionates onto its shadow distribution $\mathcal{P}_c(\sigma; p)$ with mean diameter $\bar\sigma_c(p) > \bar\sigma$ and reduced polydispersity $p_c(p) < p$.

At bulk fluid–crystal coexistence with zero bulk crystal strain ($u = 0$), the grand potential densities of the two bulk phases are equal and isotropic:
$$\omega_f(\{\mu\}) = \omega_c(\{\mu\}, u=0) = -P^*(p), \qquad P_{xx}^{\mathrm{bulk}} = P_{yy}^{\mathrm{bulk}} = P_{zz}^{\mathrm{bulk}} = P^*(p).$$
Following de Jager et al. (2024) (generalized to a continuous chemical-potential field $\mu(\sigma)$), the total grand potential of the two-interface slab decomposes independently of the Gibbs dividing surface position as
$$\Omega(L_x, L_y, L_z, T, \{\mu\}) = -P^*(p)\,L_x L_y L_z + 2 A\,\gamma_{100}(u_{xx}, u_{yy}).$$
Applying an infinitesimal tangential strain $L_x \to L_x(1 + u_{xx})$ at fixed $(L_y, L_z, T, \{\mu\})$ (so $du_{xx} = dL_x / L_x$ and $dA/dL_x = L_y$) yields the mechanical tangential pressure $P_{xx}$:
$$-P_{xx} L_y L_z = \left(\frac{\partial\Omega}{\partial L_x}\right)_{L_y, L_z, T, \{\mu\}}\!\Bigg|_{u=0} = -P^*(p)\,L_y L_z + 2 L_y \left(\gamma_{100} + \left.\frac{\partial\gamma_{100}}{\partial u_{xx}}\right|_{u=0}\right),$$
where the bulk crystal grand-potential density has zero first-order strain derivative, $\left.\partial\omega_c/\partial u_{xx}\right|_{u=0} = 0$, precisely because the coexisting crystal is unstrained and cubic ($P_{xx}^c = P_{zz}^c = P^*$). Using normal mechanical equilibrium $P_{zz} = P^*(p)$, we obtain the exact flat-interface Shuttleworth identity:
$$f_{xx} \equiv \frac{L_z}{2}\left(P_{zz} - P_{xx}\right) = \gamma_{100} + \left.\frac{\partial\gamma_{100}}{\partial u_{xx}}\right|_{u=0}. \tag{1}$$
By four-fold `(100)` square symmetry, $f_{xx} = f_{yy} = f$ and $\partial\gamma_{100}/\partial u_{xx} = \partial\gamma_{100}/\partial u_{yy}$. Positive $f_{xx} > 0$ corresponds to **tensile** surface stress ($P_{xx} < P_{zz}$); negative $f_{xx} < 0$ corresponds to **compressive** surface stress ($P_{xx} > P_{zz}$).

### 2.2 Theorem (Semi-Grand Envelope Theorem & Second-Order Le Chatelier Softening)

Let $\Omega[\rho; u] = \mathcal{F}[\rho; u] - \int d\sigma \int_V d^3\mathbf{r}\,\mu(\sigma)\rho(\mathbf{r},\sigma)$ be the exact semi-grand potential functional of the 3D species-resolved number density $\rho(\mathbf{r},\sigma)$ in a box strained laterally by $u = (u_{xx}, u_{yy})$ at fixed $(T, \{\mu(\sigma)\})$. Let $\rho^*(\mathbf{r},\sigma; u)$ be the unique equilibrium density minimizing $\Omega[\rho; u]$, satisfying the Euler–Lagrange equation
$$\left.\frac{\delta\Omega[\rho; u]}{\delta\rho(\mathbf{r},\sigma)}\right|_{\rho = \rho^*(u)} = 0 \qquad \forall\,(\mathbf{r},\sigma), \;\forall\,u. \tag{2}$$

**Proposition (First-Order Invariance & Second-Order Softening).**
1. *(Envelope / Hellmann–Feynman Theorem)* At zero bulk strain $u = 0$, the equilibrium interfacial strain derivative equals the **frozen-profile** explicit strain derivative evaluated at the unstrained equilibrium density $\rho_0^* \equiv \rho^*(\mathbf{r},\sigma; 0)$:
$$\left.\frac{d\gamma_{100}}{du_{xx}}\right|_{u=0} = \left.\frac{\partial\gamma_{100}[\rho_0^*; u]}{\partial u_{xx}}\right|_{u=0}. \tag{3}$$
In particular, linear strain-induced adaptation of the interfacial size distribution or density profile, $\partial\rho^*(\mathbf{r},\sigma)/\partial u_{xx}\big|_0$, contributes **identically zero** to $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0$ and therefore **identically zero** to the surface stress $f_{xx}$.
2. *(Second-Order Le Chatelier Softening)* Differentiating Eq. (2) once with respect to $u_{xx}$ gives $H\,\partial_{u_{xx}}\rho^* = -\partial_\rho\partial_{u_{xx}}\Omega$, where $H = \delta^2\Omega/\delta\rho\,\delta\rho|_{\rho_0^*} \succ 0$ is the positive-definite thermodynamic stability Hessian. Consequently, the equilibrium second-order surface elastic modulus satisfies
$$\left.\frac{d^2\gamma_{100}}{du_{xx}^2}\right|_{u=0} = \left.\frac{\partial^2\gamma_{100}[\rho_0^*; u]}{\partial u_{xx}^2}\right|_{u=0} - \frac{1}{2A}\left\langle \partial_\rho\partial_{u_{xx}}\Omega,\; H^{-1}\,\partial_\rho\partial_{u_{xx}}\Omega \right\rangle \le \left.\frac{\partial^2\gamma_{100}[\rho_0^*; u]}{\partial u_{xx}^2}\right|_{u=0}. \tag{4}$$

*Proof.* Differentiating $\gamma_{100}(u) = [\Omega[\rho^*(u); u] + P^* V(u)] / [2 A(u)]$ by the chain rule gives
$$\frac{d\gamma_{100}}{du_{xx}} = \frac{\partial\gamma_{100}[\rho^*; u]}{\partial u_{xx}} + \frac{1}{2A}\int d\sigma \int_V d^3\mathbf{r}\;\frac{\delta\Omega}{\delta\rho(\mathbf{r},\sigma)}\,\frac{\partial\rho^*(\mathbf{r},\sigma)}{\partial u_{xx}}.$$
The second term vanishes identically by Eq. (2), yielding Eq. (3). Differentiating $\frac{d}{du_{xx}}\Omega[\rho^*(u); u] = (\partial_{u_{xx}}\Omega)[\rho^*(u); u]$ a second time gives
$$\frac{d^2\Omega}{du_{xx}^2} = \partial_{u_{xx}}^2\Omega + \left\langle \partial_\rho\partial_{u_{xx}}\Omega,\; \partial_{u_{xx}}\rho^* \right\rangle = \partial_{u_{xx}}^2\Omega - \left\langle \partial_\rho\partial_{u_{xx}}\Omega,\; H^{-1}\,\partial_\rho\partial_{u_{xx}}\Omega \right\rangle.$$
Dividing by $2A$ (with the $A(u)$ prefactor terms identical for frozen and relaxed profiles at $u=0$ because $\Omega[\rho_0^*; 0] = \Omega[\rho^*(0); 0]$ and $\partial_{u_{xx}}\Omega[\rho_0^*; 0] = d\Omega/du_{xx}|_0$) yields Eq. (4). $\square$

*Numerical Verification.* Part 3 of `verify_all.py` tests Eqs. (3)–(4) on a solvable $M=7$ multi-species semi-grand interfacial functional solved to machine precision ($\|\nabla\Omega\|_\infty < 10^{-14}$), confirming $\left| (d\gamma/du)_{\mathrm{eq}} - (\partial\gamma/\partial u)_{\mathrm{frozen}} \right| = 1.18 \times 10^{-11}$ while $(d^2\gamma/du^2)_{\mathrm{eq}} = +42.9806$ vs. $(\partial^2\gamma/\partial u^2)_{\mathrm{frozen}} = +45.0416$ with exact Schur complement $-g^T H^{-1} g = -2.0610$ (agreement $5.3 \times 10^{-8}$).

**Physical Implication**: To explain why $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0$ rises dramatically with $p$, one must examine how polydispersity alters the **unstrained equilibrium interfacial structure** $\rho^*(\mathbf{r},\sigma; u=0)$—not linear strain-induced compositional relaxation.

### 2.3 Exact Noether Stress Tensor and Additive Species / Layer Decompositions in 3D FMT-DFT

In 3D multi-component White Bear Mark II + Tarazona tensor Fundamental Measure Theory (Oettel et al. 2010; Härtel et al. 2012), the excess Helmholtz free energy is
$$\mathcal{F}_{\mathrm{ex}}[\{\rho_\alpha\}] = \int_V d^3\mathbf{r}\,\Phi\!\left(\{n_\nu(\mathbf{r})\}\right), \qquad n_\nu(\mathbf{r}) = \sum_{\alpha=1}^M \left(\rho_\alpha * w_\nu^{(\alpha)}\right)(\mathbf{r}),$$
with four scalar weights ($n_0, n_1, n_2, n_3$), two vector weights ($\mathbf{n}_1, \mathbf{n}_2$), and one traceless symmetric rank-2 tensor weight ($\mathbf{n}_{m2}$) per species $\alpha$ of radius $R_\alpha = \sigma_\alpha / 2$, and White Bear II excess free-energy density
$$\Phi = -n_0\ln(1-n_3) + \varphi_1(n_3)\,\frac{n_1 n_2 - \mathbf{n}_1\cdot\mathbf{n}_2}{1-n_3} + \varphi_2(n_3)\,\frac{n_2^3 - 3 n_2 \mathbf{n}_2\cdot\mathbf{n}_2 + \frac{9}{2}\!\left[\mathbf{n}_2\cdot\mathbf{n}_{m2}\cdot\mathbf{n}_2 - \mathrm{Tr}(\mathbf{n}_{m2}^3)\right]}{24\pi(1-n_3)^2}, \tag{5}$$
where $\varphi_1(\eta) = 1 + \frac{2\eta - \eta^2 + 2(1-\eta)\ln(1-\eta)}{3\eta}$ and $\varphi_2(\eta) = 1 - \frac{2\eta - 3\eta^2 + 2\eta^3 + 2(1-\eta)^2\ln(1-\eta)}{3\eta^2}$.

Rescaling box coordinates $\mathbf{r} = \mathrm{diag}(L_x, L_y, L_z)\mathbf{s}$ at fixed fractional coordinates $\mathbf{s} \in [0,1)^3$ and fixed fractional species density $N_\alpha(\mathbf{s}) = V\rho_\alpha(\mathbf{r})$ (leaving ideal and chemical-potential terms dependent only on $\ln V$ via $-\rho_{\mathrm{tot}}$), differentiating $\Omega$ with respect to $L_\beta$ ($\beta \in \{x,y,z\}$) yields the exact **Noether pressure tensor** (no gradient truncation, valid for arbitrary 3D inhomogeneous densities):
$$P_{\beta\beta} = -\frac{1}{V}\left(\frac{\partial\Omega}{\partial \ln L_\beta}\right)_{\{N_\alpha(\mathbf{s})\}} = \frac{1}{V}\int_V d^3\mathbf{r}\!\left[\sum_\alpha \rho_\alpha(\mathbf{r}) - \Phi(\mathbf{r}) + \sum_\nu n_\nu(\mathbf{r})\,\frac{\partial\Phi}{\partial n_\nu}(\mathbf{r})\right] - \frac{1}{V}\sum_{\alpha=1}^M \int_V d^3\mathbf{r}\,\rho_\alpha(\mathbf{r}) \sum_\nu \left( \left[r_\beta \frac{\partial w_\nu^{(\alpha)}}{\partial r_\beta}\right] * \frac{\partial\Phi}{\partial n_\nu} \right)\!(\mathbf{r}). \tag{6}$$
Taking $f_{xx} = \frac{L_z}{2}(P_{zz} - P_{xx})$, all isotropic terms cancel identically, leaving two **exact, parameter-free additive decompositions**:
$$f_{xx} = \sum_{\alpha=1}^M f_{xx}^{(\alpha)} = \frac{1}{2}\int_0^{L_z} f_{xx}(z)\,dz, \tag{7}$$
where
$$f_{xx}^{(\alpha)} = -\frac{1}{2A}\int_V d^3\mathbf{r}\,\rho_\alpha(\mathbf{r})\sum_\nu \left( \left[z\frac{\partial w_\nu^{(\alpha)}}{\partial z} - x\frac{\partial w_\nu^{(\alpha)}}{\partial x}\right] * \frac{\partial\Phi}{\partial n_\nu} \right)\!(\mathbf{r}),$$
and $f_{xx}(z)$ is the $(x,y)$-averaged integrand summed over $\alpha$. In Fourier space, $r_\beta \partial_{r_\beta} w_\nu^{(\alpha)}(\mathbf{r}) \leftrightarrow -\partial_{k_\beta}[k_\beta \hat w_\nu^{(\alpha)}(\mathbf{k})]$, which is evaluated analytically to machine precision via Bessel-function derivatives of $\hat w_\nu^{(\alpha)}(\mathbf{k})$. Live execution of `./fmt3d_wb2_prim --selftest` (`verify_all.py` Part 1) confirms:
- 3D FFT roundtrip accuracy: `8.88e-16`;
- Noether stress tensor vs. direct finite-difference $-\partial\Omega/\partial L_\beta$ on a 3D multi-component inhomogeneous box: max error `3.73e-08`;
- Exact species-sum identity $\sum_\alpha f_{xx}^{(\alpha)} = f_{xx}$: error `5.73e-17`;
- Exact $z$-integral identity $\frac{1}{2}\int_0^{L_z} f_{xx}(z)\,dz = f_{xx}$: error `1.02e-16`;
- Functional derivative $c_1(\mathbf{r})$ vs. finite-difference $-\delta\mathcal{F}_{\mathrm{ex}}/\delta\rho$: relative error `1.43e-07`.

---

## 3. Method 1: 3D Multi-Component White Bear II FMT-DFT

### 3.1 Numerical Discretization and Convergence

We discretize the Gaussian parent fluid distribution $\mathcal{P}_f(\sigma; p)$ with $M = 7$ Gauss–Hermite quadrature species $\sigma_\alpha = 1 + p\sqrt{2}\,x_\alpha^{\mathrm{GH}}$ and fluid mole fractions $x_\alpha^f = w_\alpha^{\mathrm{GH}}/\sqrt{\pi}$ ($\alpha = 0,\dots,6$; verified against $M=5$ and $M=9$ to $0.04\%$ in bulk coexistence). Using the primitive `(100)` FCC unit cell ($a/\sqrt{2} \times a/\sqrt{2} \times a$, containing $2$ lattice sites per cell) on a $32 \times 32 \times 48$ grid ($\Delta x = \Delta y \approx 0.035\bar\sigma$, $\Delta z \approx 0.033\bar\sigma$), we first solve exact bulk fluid–crystal coexistence ($\omega_f = \omega_c$, $P_{xx}^c = P_{yy}^c = P_{zz}^c = P^*$, $|P_{zz}^c - P_{xx}^c| < 2\times 10^{-3}$, $|\omega_c - \omega_f| < 2.5\times 10^{-5}$) by alternating fluid density updates and lattice-constant optimization.

We then embed a crystal slab inside a $32 \times 32 \times (48 N_{cz})$ periodic box ($N_{cz} = 12$, grid $32 \times 32 \times 576$, $L_z \approx 18.8\bar\sigma$; plus a finite-slab-length convergence check at $N_{cz} = 18$, grid $32 \times 32 \times 864$, $L_z = 28.1\bar\sigma$) and minimize the exact 3D semi-grand potential using diagonally preconditioned L-BFGS in $\phi_\alpha(\mathbf{r}) = \sqrt{\rho_\alpha(\mathbf{r})}$ coordinates with variationally consistent positivity projection of $(n_0, n_1, n_2, T_3)$ to prevent Fourier-Gibbs ringing near $n_3 \to 1^-$ (verified identically in both $\mathcal{F}_{\mathrm{ex}}$ and the Noether stress tensor by `--selftest`).

### 3.2 Bulk Coexistence and Crystal Fractionation Validation

Table 1 compares our 3D WBII FMT-DFT bulk coexistence and crystal fractionation against Castagnède et al. (2025) EDMC (`Zenodo FIG4` & `FIG5`, converting their reported crystal radii $R_c$ to diameters $\bar\sigma_c = 2R_c$ and $p_c = \mathrm{std}(R_c)/R_c$).

| $p$ | $P^*_{\mathrm{FMT}}$ | $P^*_{\mathrm{EDMC}}$ | $\eta_f^{\mathrm{FMT}}$ | $\eta_c^{\mathrm{FMT}}$ | $\rho_f^{\mathrm{FMT}}$ | $\rho_c^{\mathrm{FMT}}$ | $a^*_{\mathrm{FMT}}$ | $\bar\sigma_c^{\mathrm{FMT}}$ | $\bar\sigma_c^{\mathrm{EDMC}}$ | $p_c^{\mathrm{FMT}}$ | $p_c^{\mathrm{EDMC}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | 12.027 | 11.565 | 0.4964 | 0.5490 | 0.9480 | 1.0486 | 1.5625 | 1.00000 | 1.00000 | 0.00000 | 0.00000 |
| 0.02 | 12.159 | 11.742 | 0.4979 | 0.5473 | 0.9497 | 1.0397 | 1.5669 | 1.00139 | 1.00138 | 0.01961 | 0.01957 |
| 0.04 | 12.641 | 12.367 | 0.5030 | 0.5497 | 0.9560 | 1.0287 | 1.5724 | 1.00538 | 1.00542 | 0.03715 | 0.03652 |
| 0.06 | 13.410 | 13.379 | 0.5108 | 0.5545 | 0.9652 | 1.0145 | 1.5797 | 1.01177 | 1.01188 | 0.05145 | 0.04918 |
| 0.08 | 14.422 | 14.778 | 0.5206 | 0.5625 | 0.9755 | 0.9979 | 1.5885 | 1.02097 | 1.02122 | 0.06224 | 0.05632 |
| 0.10 | 15.662 | — | 0.5318 | 0.5736 | 0.9861 | 0.9783 | 1.5990 | 1.03350 | — | 0.06910 | — |

Key validations:
- Bulk fluid WBII EOS matches Castagnède EDMC coexistence pressures and linear chemical-potential slopes $c_1 = \partial\mu_{\mathrm{ex}}/\partial\sigma|_1$ to $\le 0.50\%$ across $p = 0.02\text{--}0.14$ (`verify_all.py` Part 2).
- Crystal mean diameter shift $\bar\sigma_c(p)$ matches Castagnède EDMC to **$< 0.025\%$** across $p = 0.00\text{--}0.08$!
- At $p = 0.10$ (inside the direct-coexistence gap of Castagnède et al. 2025), FMT-DFT cleanly captures the number-density crossing $\rho_c = 0.9783 < \rho_f = 0.9861$ (while crystal packing fraction remains higher, $\eta_c = 0.5736 > \eta_f = 0.5318$).

### 3.3 Planar `(100)` Shuttleworth Decomposition in 3D FMT-DFT

Table 2 reports the converged 3D WBII FMT-DFT interfacial free energy $\gamma_{100}^{\mathrm{FMT}}(p)$, exact Noether surface stress $f_{xx}^{\mathrm{FMT}}(p)$ (with $f_{yy}$ agreeing to $< 4\times 10^{-4}$), and Shuttleworth strain derivative $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0^{\mathrm{FMT}} = f_{xx}^{\mathrm{FMT}} - \gamma_{100}^{\mathrm{FMT}}$ across $p \in [0.00, 0.10]$.

| $p$ | $N_{cz}$ | $\gamma_{100}^{\mathrm{FMT}}$ | $f_{xx}^{\mathrm{FMT}}$ | $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0^{\mathrm{FMT}}$ | $\Delta f_{xx}^{\mathrm{FMT}}$ | $\Delta\gamma_{100}^{\mathrm{FMT}}$ | $\Delta(\partial\gamma/\partial u_{xx})|_0^{\mathrm{FMT}}$ | Share from $\Delta\gamma$ | Share from $\Delta(\partial\gamma/\partial u_{xx})$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | 12 | 0.6854 | $-0.3571$ | $-1.0425$ | 0.0000 | 0.0000 | 0.0000 | — | — |
| 0.00 | 18 | 0.6772 | $-0.3839$ | $-1.0611$ | *(finite-size check)* | $(-1.20\%)$ | $(+1.79\%)$ | — | — |
| 0.02 | 12 | 0.6860 | $-0.1399$ | $-0.8259$ | $+0.2172$ | $+0.0006$ | $+0.2165$ | $+0.3\%$ | **$+99.7\%$** |
| 0.04 | 12 | 0.6721 | $+0.0567$ | $-0.6155$ | $+0.4137$ | $-0.0133$ | $+0.4270$ | $-3.2\%$ | **$+103.2\%$** |
| 0.06 | 12 | 0.6651 | $+0.2143$ | $-0.4508$ | $+0.5713$ | $-0.0203$ | $+0.5916$ | $-3.6\%$ | **$+103.6\%$** |
| 0.08 | 12 | 0.6590 | $+0.2762$ | $-0.3828$ | $+0.6333$ | $-0.0265$ | $+0.6597$ | $-4.2\%$ | **$+104.2\%$** |
| 0.10 | 12 | 0.6715 | $+0.3455$ | $-0.3260$ | $+0.7025$ | $-0.0139$ | $+0.7165$ | $-2.0\%$ | **$+102.0\%$** |

Key findings from Method 1:
1. **Monodisperse benchmark**: $\gamma_{100}^{\mathrm{FMT}}(0) = 0.6854$ (`0.6772` at $N_{cz} = 18$) reproduces Härtel et al. (2012)'s published WBII FMT-DFT value $\beta\gamma_{100}\sigma^2 = 0.687(1)$ to $0.23\%$, and $f_{xx}^{\mathrm{FMT}}(0) = -0.357$ (`-0.384` at $N_{cz} = 18$) agrees in sign and magnitude with simulation benchmarks ($-0.24(4)$ in de Jager et al. 2024; $-0.17(6)$ in Davidchack & Laird 1998; note mean-field DFT systematically overestimates $\gamma_{100}$ by $\sim 0.10$ and shifts $f_{xx}(0)$ slightly more negative due to the absence of capillary fluctuations).
2. **First-principles reproduction of the sign change**: With zero adjustable parameters, 3D WBII FMT-DFT reproduces the compressive-to-tensile sign change of $f_{xx}(p)$, crossing zero at $p^*_{\mathrm{FMT}} = 0.0342$ (within $\Delta p \approx 0.010$ of $p^*_{\mathrm{EDMC}} = 0.0439(3)$!).
3. **Unambiguous attribution**: Across the entire sign-change window $p = 0.00 \to 0.06$ (and out to $p = 0.10$), $\gamma_{100}^{\mathrm{FMT}}(p)$ actually **decreases slightly** by $\sim 2\text{--}4\%$ (`0.6854 -> 0.6651 -> 0.6590 -> 0.6715`), contributing **$-3.6\%$** of $\Delta f_{xx}$ ($p = 0 \to 0.06$), whereas $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0^{\mathrm{FMT}}$ rises monotonically by `$+0.5916$` (`-1.0425 -> -0.4508`), accounting for **$+103.6\%$** of the sign change!

---

## 4. Method 2: Direct 3D Semi-Grand Mold Integration MC + Castagnède EDMC

Because mean-field DFT omits long-wavelength capillary fluctuations and slightly overestimates absolute $\gamma_{100}$, we independently measure $\gamma_{100}^{\mathrm{MC}}(p)$ directly in **exact 3D polydisperse hard-sphere Monte Carlo simulations** and combine it with Castagnède et al. (2025)'s direct-coexistence surface stresses.

### 4.1 Semi-Grand-Canonical Mold Integration Protocol

We generalize the exact Mold Integration method of Espinosa, Vega, and Sanz (2014) to the isothermal–isobaric semi-grand canonical ensemble ($N, P^*, T, \delta\mu(\sigma)$) in `src/mold_sgc_mc.cpp`:
- **System**: $N = 1296$ hard spheres in a periodic box with fixed transverse cross-section $L_x = L_y = 6 a(p)$ matching a $6 \times 6$ `(100)` FCC crystal slab ($A = 36 a(p)^2$) and fluctuating $L_z$ coupled to the exact Castagnède et al. (2025) coexistence pressure $P^*(p)$ (from `Zenodo FIG4`).
- **Semi-grand size moves**: Continuous diameter-resize Metropolis trials on $\sigma \in [\max(0.45, 1-5p), 1+5p]$ using Castagnède et al.'s exact coexistence chemical-potential difference $\delta\mu(\sigma; p) = c_1(\sigma-1) + c_2(\sigma-1)^2 + c_3(\sigma-1)^3$, maintaining the exact Gaussian parent fluid distribution in the bulk while allowing free compositional fractionation inside the mold and growing crystal layers.
- **Mold potential**: $N_w = 72$ attractive square-well sites placed at the equilibrium positions of one `(100)` crystal bilayer ($2$ atomic planes $\times 36$ sites/plane), each with well radius $r_w$ and maximum depth $\beta\varepsilon_m = 7.5$ (exact Espinosa et al. 2014 `(100)` hard-sphere parameter).
- **Thermodynamic integration**: For each $(p, r_w)$ above the optimal induction radius $r_w^o(p)$ (so no spontaneous crystal slab nucleates during reversible integration), the reversible work of turning on the mold from $\varepsilon = 0$ to $\varepsilon_m$ is integrated using 12-point Gauss–Legendre quadrature over $\lambda = \varepsilon/\varepsilon_m \in [0, 1]$:
$$\beta\gamma(p; r_w) = \frac{\beta\varepsilon_m}{2A}\left[N_w - \int_0^1 \left\langle N_{\mathrm{occ}}(\lambda)\right\rangle_{N, P^*, T, \delta\mu}\,d\lambda\right], \tag{8}$$
where $N_{\mathrm{occ}}$ is the number of occupied mold wells. Every 12-node quadrature point is integrated independently with uniform high-precision equilibration and production sweeps (`18,000` eq + `40,000` prod = `58,000` sweeps at $r_w = 0.34$ across all $p = 0.00\text{--}0.14$, plus `58,000`-sweep confirmation at $r_w = 0.37$ for $p = 0.00, 0.06$, and `20,000`-sweep runs at $r_w = 0.37, 0.40$ across all $p$; top-node occupancy $\langle N_{\mathrm{occ}}(\lambda_{12})\rangle \ge 71.93/72$ in all 58k-sweep runs). Uncertainties are computed from block standard errors across 10 production blocks per Gauss–Legendre node propagated via the quadrature weights.
- **Optimal induction radius $r_w^o(p)$**: At $p = 0$, Espinosa et al. (2014) established $r_w^o(0) = 0.315 \pm 0.005\,\bar\sigma$. Direct `40,000`-sweep induction-bracketing trajectories (`8` independent trajectories per $(p, r_w)$) confirm a sharp drop in induced crystal-cluster size $\langle N_{c,\max}\rangle$ between $r_w = 0.310$ and $0.325$ at both $p = 0.00$ (`89.5 -> 55.5`) and $p = 0.06$ (`152.8 -> 49.0`), fully consistent with lattice-constant scaling $r_w^o(p) = r_w^o(0)\,[a(p)/a(0)]$. To eliminate any extrapolation ambiguity, we evaluate **four independent protocols**:
  - **Protocol A**: Per-$p$ 3-radius weighted linear regression ($r_w \in \{0.34, 0.37, 0.40\}$) extrapolated to lattice-scaled $r_w^o(p) = (0.315 \pm 0.005)\,a(p)/a(0)$.
  - **Protocol B**: Uniform 58,000-sweep $r_w = 0.34$ series extrapolated to lattice-scaled $r_w^o(p)$ using the pooled well-equilibrated slope $s_{\mathrm{pool}} = -1.604 \pm 0.073$ (over $p \le 0.08$, removing any finite-equilibration bias in 20k-sweep high-$p$ $r_w = 0.37/0.40$ points).
  - **Protocol C**: Per-$p$ 3-radius weighted linear regression extrapolated to **constant** $r_w^o = 0.315 \pm 0.005$ (conservative upper-bound sensitivity test for $\Delta\gamma$).
  - **Protocol D**: Raw unextrapolated uniform 58,000-sweep $\gamma(p; r_w = 0.34)$ differences (zero extrapolation).

### 4.2 Direct Simulation Results and Shuttleworth Attribution

Table 3 presents the complete raw 58,000-sweep $\gamma(p; r_w=0.34)$ measurements, extrapolated $\gamma_{100}^{\mathrm{MC}}(p)$ under Protocols A and B, exact Castagnède et al. (2025) / de Jager et al. (2024) `FCC_a` surface stresses $f_{xx}^{\mathrm{EDMC}}(p)$ ($1\sigma$ SE), and the resulting Shuttleworth strain derivative $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0^{\mathrm{sim}}(p) = f_{xx}^{\mathrm{EDMC}}(p) - \gamma_{100}^{\mathrm{MC}}(p)$.

| $p$ | $\gamma^{\mathrm{MC}}(r_w=0.34)$ (58k) | $\gamma_{100}^{\mathrm{MC}}$ [Prot. A] | $\gamma_{100}^{\mathrm{MC}}$ [Prot. B] | $f_{xx}^{\mathrm{EDMC}}$ ($1\sigma$ SE) | $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0$ [Prot. A] | $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0$ [Prot. B] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | $0.5538 \pm 0.0061$ | $0.5901 \pm 0.0112$ | $0.5939 \pm 0.0102$ | $-0.2400 \pm 0.0400$ | $-0.8301 \pm 0.0416$ | $-0.8339 \pm 0.0413$ |
| 0.02 | $0.5776 \pm 0.0100$ | $0.6195 \pm 0.0165$ | $0.6170 \pm 0.0130$ | $-0.0618 \pm 0.0017$ | $-0.6813 \pm 0.0166$ | $-0.6788 \pm 0.0131$ |
| 0.04 | $0.5578 \pm 0.0057$ | $0.6065 \pm 0.0119$ | $0.5956 \pm 0.0100$ | $-0.0231 \pm 0.0017$ | $-0.6295 \pm 0.0120$ | $-0.6186 \pm 0.0102$ |
| 0.06 | $0.5618 \pm 0.0065$ | $0.6067 \pm 0.0121$ | $0.5977 \pm 0.0105$ | $+0.0952 \pm 0.0030$ | $-0.5115 \pm 0.0125$ | $-0.5024 \pm 0.0109$ |
| 0.08 | $0.5456 \pm 0.0059$ | $0.5771 \pm 0.0111$ | $0.5795 \pm 0.0102$ | $+0.1232 \pm 0.0124$ | $-0.4539 \pm 0.0167$ | $-0.4563 \pm 0.0160$ |
| 0.12 | $0.5727 \pm 0.0054$ | $0.5992 \pm 0.0100$ | $0.6002 \pm 0.0099$ | $+0.2273 \pm 0.0083$ | $-0.3719 \pm 0.0130$ | $-0.3729 \pm 0.0129$ |
| 0.14 | $0.5833 \pm 0.0097$ | $0.6161 \pm 0.0127$ | $0.6050 \pm 0.0128$ | $+0.4318 \pm 0.0108$ | $-0.1843 \pm 0.0166$ | $-0.1731 \pm 0.0167$ |

Key validations and conclusions from Method 2:
1. **Monodisperse benchmark**: At $p = 0$, our 58k-sweep value $\gamma^{\mathrm{MC}}(0; r_w=0.34) = 0.5538 \pm 0.0061$ agrees with Espinosa et al. (2014) (`0.560` at $r_w = 0.34$) to $1.0\sigma$, and our extrapolated $\gamma_{100}^{\mathrm{MC}}(0) = 0.590 \pm 0.011$ (Prot. A) / $0.594 \pm 0.010$ (Prot. B) agrees within $0.3\text{--}0.6\sigma$ with both Espinosa et al. (2014) (`0.586(8)`) and Davidchack (2010) cleaving (`0.5820(19)`, quoted in Härtel et al. 2012).
2. **Flatness of $\gamma_{100}(p)$ across the sign change**: Across $p \in [0.00, 0.08]$, $\gamma_{100}^{\mathrm{MC}}(p)$ remains virtually flat within $\sim 0.02\,k_BT/\bar\sigma^2$ around $0.60\,k_BT/\bar\sigma^2$, and even at $p = 0.14$ rises by only $+0.011 \pm 0.016$ (Prot. B) to $+0.026 \pm 0.017$ (Prot. A). Even using the high-precision interval $p = 0.02 \to 0.06$ (avoiding the larger $\pm 0.04$ monodisperse stress uncertainty, where $\Delta f_{xx} = +0.1571 \pm 0.0035$), $\Delta\gamma_{100}^{\mathrm{MC}} = -0.013 \pm 0.020$ (Prot. A) / $-0.019 \pm 0.017$ (Prot. B), confirming zero significant increase in $\gamma_{100}$ across the sign change.
3. **Complete robustness across all four protocols**: Across $p = 0.00 \to 0.06$ ($\Delta f_{xx} = +0.335 \pm 0.040$), $\Delta(\partial\gamma_{100}/\partial u_{xx})|_0$ accounts for **$95.1\% \pm 5.0\%$** (Prot. A), **$98.9\% \pm 4.4\%$** (Prot. B), **$93.8\% \pm 5.1\%$** (Prot. C, fixed $r_w^o = 0.315$), and **$97.6\% \pm 2.7\%$** (Prot. D, raw $r_w = 0.34$). Across the full freezing line $p = 0.00 \to 0.14$ ($\Delta f_{xx} = +0.672 \pm 0.041$), $\Delta(\partial\gamma_{100}/\partial u_{xx})|_0$ accounts for **$94.0\text{--}98.4\%$** across all four protocols!

---

## 5. Microscopic Origin of the Strain-Derivative Shift

Because Theorem 2 proves that $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0$ is completely fixed by the *unstrained* equilibrium density profile $\rho^*(\mathbf{r},\sigma; u=0)$, the exact Noether decompositions of Eq. (7) expose the microscopic physics without ambiguity.

### 5.1 Species-Resolved Noether Stress Decomposition

Grouping the $M = 7$ Gauss–Hermite species into small spheres ($\sigma < 1$, $a = 0,1,2$), fluid-mean spheres ($\sigma = 1.000$, $a = 3$), and large spheres ($\sigma > 1$, $a = 4,5,6$), Table 4 shows the exact contributions $f_{xx}^{(\mathrm{group})} = \sum_{a \in \mathrm{group}} f_{xx}^{(a)}$ (summing identically to $f_{xx}^{\mathrm{FMT}}$):

| $p$ | $\bar\sigma_c(p)$ | $a^*(p)$ | Small ($\sigma < 1$) | Fluid-Mean ($\sigma = 1.000$) | Large ($\sigma > 1$) | Total $f_{xx}^{\mathrm{FMT}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | 1.00000 | 1.5625 | — | $-0.3571$ | — | $-0.3571$ |
| 0.02 | 1.00139 | 1.5669 | $+0.0259$ | $-0.0590$ | $-0.1069$ | $-0.1399$ |
| 0.04 | 1.00538 | 1.5724 | $+0.1101$ | **$+0.0474$** | $-0.1008$ | $+0.0567$ |
| 0.06 | 1.01177 | 1.5797 | $+0.1465$ | **$+0.1456$** | $-0.0779$ | $+0.2143$ |
| 0.08 | 1.02097 | 1.5885 | $+0.1410$ | **$+0.2120$** | $-0.0768$ | $+0.2762$ |
| 0.10 | 1.03350 | 1.5990 | $+0.1145$ | **$+0.2943$** | $-0.0634$ | $+0.3455$ |

This table provides a smoking-gun microscopic signature:
- **Large spheres ($\sigma > 1$) remain compressive at every polydispersity** (`-0.107 -> -0.063`), because their size is comparable to or larger than the crystal mean $\bar\sigma_c(p)$.
- **Even the fluid-mean species $\sigma = 1.000$ flips dramatically from compressive (`-0.059` at $p=0.02$) to strongly tensile (`+0.146` at $p=0.06$, `+0.294` at $p=0.10$)!** Why? At $p = 0.02$, $\sigma = 1.000$ essentially equals $\bar\sigma_c = 1.0014$, so it experiences monodisperse-like lateral crowding; by $p = 0.06\text{--}0.10$, crystal fractionation has dilated the FCC lattice constant to $a^* = 1.580\text{--}1.599$ ($\bar\sigma_c = 1.012\text{--}1.034$), leaving $\sigma = 1.000$ spheres **undersized relative to the crystal template** and therefore under strong lateral tension!

### 5.2 Layer-Resolved ($z$-Profile) Stress and Composition Balance

Averaging over the two symmetric interfaces in the $N_{cz} = 12$ slab (one cell = one FCC lattice period $a^*(p)$ along $z$), Table 5 resolves both the local mean diameter $\langle\sigma\rangle(z)$ and the integrated tangential stress contribution $\int_{\text{cell}} f_{xx}(z)\,dz$ across the six symmetry-paired zones:

| $p$ | Bulk crystal core (cells 5,6) | Sub-surface crystal (cells 4,7) | Outer crystal surface (cells 3,8) | Interfacial transition (cells 2,9) | Fluid layering peak (cells 1,10) | Far fluid (cells 0,11) | $\langle\sigma\rangle_{\text{cell 3}}$ vs $\bar\sigma_c$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | $-0.0006$ | $-0.0352$ | **$-0.0844$** | $+0.7773$ | **$-0.8609$** | $-0.1536$ | $1.0000$ vs $1.0000$ |
| 0.02 | $+0.0021$ | $-0.0276$ | **$+0.0068$** | $+0.8451$ | **$-0.8152$** | $-0.1508$ | $1.0006$ vs $1.0014$ |
| 0.04 | $-0.0007$ | $-0.0127$ | **$+0.0632$** | $+0.8969$ | **$-0.6938$** | $-0.1974$ | $1.0026$ vs $1.0054$ |
| 0.06 | $+0.0004$ | $-0.0024$ | **$+0.1447$** | $+0.8953$ | **$-0.6188$** | $-0.2065$ | $1.0063$ vs $1.0117$ |
| 0.08 | $-0.0024$ | $+0.0053$ | **$+0.1858$** | $+0.8529$ | **$-0.5592$** | $-0.2078$ | $1.0123$ vs $1.0208$ |
| 0.10 | $-0.0019$ | $+0.0099$ | **$+0.2522$** | $+0.8108$ | **$-0.5460$** | $-0.1799$ | $1.0215$ vs $1.0333$ |

Every physical ingredient is now quantitatively accounted for:
1. **Stress-free bulk crystal core**: Cells 5 & 6 contribute $|f_{xx}^{\mathrm{core}}| < 0.0025$ at all $p$, confirming genuine unstrained bulk equilibrium.
2. **Channel A — Outer crystal surface coherency tension (`cells 3, 8`, swing `$+0.337$` from $p=0 \to 0.10$, `$+0.229$` from $p=0 \to 0.06$)**: At $p = 0.06$, the outer crystal layer has local mean diameter $\langle\sigma\rangle = 1.0063$, which is $0.54\%$ smaller than the bulk crystal $\bar\sigma_c = 1.0117$ (and $1.14\%$ smaller at $p = 0.10$: $1.0215$ vs $1.0333$), while epitaxially locked to the dilated bulk lattice $a^*(p)$. This built-in tensile mismatch flips the outer crystal layer from compressive (`-0.084`) to strongly tensile (`+0.145` at $p=0.06$, `+0.252` at $p=0.10$), directly making $\left.\partial\gamma_{100}/\partial u_{xx}\right|_0$ much less negative (stretching an already under-filled outer lattice relieves far less lateral crowding than in the monodisperse case).
3. **Channel B — Fluid-side layering relaxation (`cells 1, 10`, swing `$+0.315$` from $p=0 \to 0.10$, `$+0.242$` from $p=0 \to 0.06$)**: The deep monodisperse fluid-side compressive peak (`-0.861`) arises from sharp commensurate packing of uniform spheres against the square crystal surface. Increasing polydispersity smears this layering and widens the crystal lattice relative to $\bar\sigma_f = 1$, relaxing the compressive peak by $28\%$ at $p = 0.06$ and $37\%$ at $p = 0.10$.
4. **Interfacial transition zone (`cells 2, 9`)**: Provides an additional $+0.118$ tensile boost between $p = 0$ and $p = 0.06$ (`+0.777 -> +0.895`). Together, Channels A and B + the transition zone account quantitatively for the entire $+0.571$ ($p=0 \to 0.06$) and $+0.703$ ($p=0 \to 0.10$) swing in $f_{xx}$.

---

## 6. Reconciliation with Auer & Frenkel (2001) and Castagnède et al. (2025)

1. **Auer & Frenkel (2001)** (*Nature* 413, 711–713) found that crystal nucleation in polydisperse hard spheres is strongly suppressed at $p \approx 0.05$ due to a sharp increase in the effective nucleation interfacial free energy $\gamma_{\mathrm{eff}}(p)$ at high fluid supersaturation under *canonical* (fixed-composition) fluid conditions. By contrast, PC-008139 asks about the planar `(100)` interface **at equilibrium coexistence along the freezing line**, where the crystal is fully fractionated onto the shadow curve ($\bar\sigma_c > \bar\sigma_f$, $p_c < p$) and the interface freely exchanges particle sizes with the reservoir. Along this equilibrium cloud–shadow boundary, rising coexistence pressure $P^*(p)$ is nearly compensated by smooth interfacial compositional grading and the narrowing density jump $\rho_c - \rho_f$, keeping $\gamma_{100}(p)$ flat to within $\sim 3\%$ across the sign change.
2. **Castagnède, Filion & Smallenburg (2025)** (*J. Chem. Phys.* 163, 134121) posed two candidate explanations for the sign change in $f_{xx}(p)$: (i) a pressure-driven increase in $\gamma$, and (ii) a reduction in the magnitude of the negative strain derivative $\partial\gamma/\partial u_{xx}$ via particle-size adaptation. Our results decisively rule out (i) ($< 7\%$ contribution, best estimates $-3.6\%$ in FMT-DFT and $+1\text{--}5\% \pm 5\%$ in direct MC) and confirm (ii) quantitatively ($95\text{--}100\%$ of $\Delta f_{xx}$), while refining the microscopic mechanism of (ii) via the Semi-Grand Envelope Theorem: it is not *dynamic* linear adaptation to applied strain (which contributes identically zero at first order), but rather the **static equilibrium fractionation mismatch ($\bar\sigma_c > \langle\sigma\rangle(z)$ on the dilated crystal lattice $a^*(p)$) combined with polydisperse fluid-layering smearing** that drives $\partial\gamma_{100}/\partial u_{xx}\big|_0$ sharply upward and flips $f_{xx}$ from compressive to tensile.

---

## 7. Verified References

1. A. Castagnède, L. Filion, and F. Smallenburg, *"Freezing line of polydisperse hard spheres via direct-coexistence simulations"*, *J. Chem. Phys.* **163**, 134121 (2025), https://arxiv.org/abs/2505.14360, and supporting data package https://doi.org/10.5281/zenodo.15470568.
2. M. de Jager, C. Vega, P. Montero de Hijes, F. Smallenburg, and L. Filion, *"Statistical mechanics of crystal nuclei of hard spheres"*, *J. Chem. Phys.* **161**, 184501 (2024), https://arxiv.org/abs/2407.04394.
3. S. Auer and D. Frenkel, *"Suppression of crystal nucleation in polydisperse colloids due to increase of the surface free energy"*, *Nature* **413**, 711–713 (2001), https://ir.amolf.nl/pub/1158.
4. M. Oettel, S. Görig, A. Härtel, H. Löwen, M. Radu, and T. Schilling, *"Free energies, structure, and nucleation properties of hard spheres from fundamental measure theory"* (arXiv title: *"Free energies, vacancy concentrations and density distribution anisotropies in hard-sphere crystals: A combined density functional and simulation study"*), *Phys. Rev. E* **82**, 051404 (2010), https://arxiv.org/abs/1009.0613.
5. A. Härtel, M. Oettel, R. E. Rozas, S. U. Egelhaaf, J. Horbach, and H. Löwen, *"Tension and stiffness of the hard sphere crystal-fluid interface"*, *Phys. Rev. Lett.* **108**, 226101 (2012), https://arxiv.org/abs/1203.2857.
6. J. R. Espinosa, C. Vega, and E. Sanz, *"The mold integration method for the calculation of the crystal-fluid interfacial free energy from simulations"*, *J. Chem. Phys.* **141**, 134709 (2014), https://arxiv.org/abs/1411.7162.

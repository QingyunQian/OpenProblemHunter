# PC-005295: Geometric Order Beyond Packing Fraction and Mean Coordination, and the Hyperstaticity–Stability Relationship in High-Dispersity Ultrastable Sphere Packings

**Problem ID:** `PC-005295` (`PC-5295`, Soft Matter)
**Primary Reference:** R. S. Hoy, *Ultrastable jammed sphere packings with a wide range of particle dispersities*, Phys. Rev. E **112**, 045417 (2025), `https://arxiv.org/abs/2506.16521`.

---

## Executive Summary

We resolve both open questions posed in **PC-005295** for three-dimensional frictionless spheres drawn from the truncated inverse-cubic diameter distribution $P_{\mathcal{R}}(\sigma) \propto \sigma^{-3}$ across the high-dispersity regime $\Delta = \mathrm{std}(\sigma)/\mathrm{mean}(\sigma) \in [0.25, 0.50]$, comparing plain Lubachevsky–Stillinger-like growth (`LS`) against the augmented protocol incorporating swap Monte Carlo and late transient diameter adjustments (`LS+SWAP+TDOF`, achieving hyperstatic mean contact count $Z \approx 6.5\text{--}6.6$ and an enhanced large-$Z$ contact tail), together with intermediate (`LS+SWAP`) and matched-$\phi$ / matched-$\langle Z \rangle$ overcompressed `LS` controls (`LS-match-phi`, `LS-match-Z`):

1. **Why $g(r)$ and $S(q)$ fail, and why global $\phi$ is blind to small-sphere caging (Theorem 1).**
   We prove analytically that for $P_{\mathcal{R}}(\sigma) \propto \sigma^{-3}$, the pair-contact distance $\sigma_{ij} = (\sigma_i+\sigma_j)/2$ has relative width $\mathrm{CV}(\sigma_{ij}) = \Delta/\sqrt{2} \in [0.1768, 0.3536]$ over diameter ratios $\mathcal{R} = \sigma_{\max}/\sigma_{\min} \in [2.3904, 5.9064]$, smearing out the radial coordination shells of $g(r)$ and peaks of $S(q)$ (whose leave-one-out profile classification AUC collapses to $0.52\text{--}0.64$ for $\Delta \ge 0.35$). Simultaneously, the solid-volume share carried by the smallest half of particles collapses algebraically as
   $$F_V\!\left(\tfrac{1}{2}; \mathcal{R}\right) = \frac{\sqrt{2/(1 + \mathcal{R}^{-2})} - 1}{\mathcal{R} - 1},$$
   falling from $21.91\%$ at $\Delta = 0.25$ to just **$8.04\%$ at $\Delta = 0.50$**. Because global $\phi$ is a $\sigma_i^3$-weighted harmonic average, $\phi$ is structurally insensitive to whether the smallest $50\%$ of spheres sit as loose rattlers inside oversized pores or pack tightly as load-bearing Apollonian wedges.

2. **Exact Parameter-Free Geometric Order Statistics Strictly Beyond $(\phi, \langle Z \rangle)$ (Theorem 2).**
   Using the exact 3D Radical-Voronoi (Laguerre power) tessellation $\{\mathcal{V}_i^{\mathrm{rad}}\}_{i=1}^N$ with local packing fraction $\phi_i^{\mathrm{rad}} = v_i / V_i^{\mathrm{rad}}$ and local log-clearance $\eta_i = -\frac{1}{3}\ln \phi_i^{\mathrm{rad}}$, we prove the exact algebraic **Volume-Weight Heterogeneity Identity**:
   $$\Psi_{\mathrm{het}} \equiv \phi \left\langle \frac{1}{\phi_i^{\mathrm{rad}}} \right\rangle_N - 1 = -\frac{\phi}{\langle \sigma_i^3 \rangle_N}\,\mathrm{Cov}_N\!\left(\sigma_i^3, \frac{1}{\phi_i^{\mathrm{rad}}}\right).$$
   Together with its two complementary cutoff-free Radical-Voronoi companions—(a) the **cell isoperimetric sphericity** $\Psi_{\mathrm{iso}} = \langle 36\pi(V_i^{\mathrm{rad}})^2/(A_i^{\mathrm{rad}})^3\rangle_N$, which is strictly invariant under isotropic overcompression of plain `LS` ($|\Delta\Psi_{\mathrm{iso}}| \le 0.0013$ across `LS`, `LS-match-phi`, and `LS-match-Z`) yet separates `LS+SWAP+TDOF` with **AUC $= 1.000$** ($|d| = 5.84\text{--}17.51$) across all $\Delta \in [0.25, 0.50]$ and linear partial-OLS residual **AUC $= 0.990\text{--}1.000$** ($1 - R^2 = 0.136\text{--}0.983$) controlling for $(\phi, \langle Z \rangle)$, and (b) **multi-scale Apollonian cage-closure statistics** (the exact Morse–Corwin inscribed-sphere log-clearance $\Psi_{\mathrm{ins}} = \langle \ln(R_i^{\mathrm{ins}}/R_i) \rangle_N$ via 4D linear programming, mean 4th-neighbor gap $\Psi_{\mathrm{4gap}}$, log-clearance dispersion $\Psi_\eta = \mathrm{Std}(\eta_i)$, and scale slope $\beta_{\eta\sigma}$), where $\Psi_{\mathrm{ins}}$ and $\Psi_{\mathrm{4gap}}$ achieve **AUC $= 1.000$** across all 16 pairwise contrasts (`LS`, `LS-match-phi`, `LS-match-Z`, and `LS+SWAP` vs. `LS+SWAP+TDOF`) and $\Psi_{\mathrm{het}}, \Psi_\eta$ reach partial-OLS residual **AUC $= 1.000$** at high dispersity ($\Delta = 0.45, 0.50$)—these statistics directly measure **cross-scale spatial co-organization of sphere sizes and Voronoi cages**, capturing structural order strictly orthogonal to $(\phi, \langle Z \rangle)$.

3. **Exact Coordination-Distribution & Nonaffine Decomposition of Bulk and Shear Moduli (Theorem 3).**
   Under identical purely repulsive contact laws—both Hertzian ($U_{ij} = \frac{2\varepsilon}{5} R_{ij}^{1/2}(\sigma_{ij}-r_{ij})^{5/2}$) and Harmonic ($U_{ij} = \frac{\varepsilon}{2}(1-r_{ij}/\sigma_{ij})^2$)—we prove the exact prestress-inclusive affine–nonaffine elastic moduli identities $K = K_{\mathrm{aff}} - K_{\mathrm{na}}$ and $G = G_{\mathrm{aff}} - G_{\mathrm{na}}$ (verified against finite-difference AQS slopes to $\le 8.6\times 10^{-7}$) and the exact **four-factor log-decomposition** (verified to $\le 2.6\times 10^{-14}$):
   $$\ln\frac{M_{\mathrm{aug}}}{M_{\mathrm{LS}}} = \ln\frac{\rho_{\mathrm{aug}}}{\rho_{\mathrm{LS}}} + \ln\frac{Z_{\mathrm{act},\mathrm{aug}}}{Z_{\mathrm{act},\mathrm{LS}}} + \ln\frac{\bar{w}_{M,\mathrm{aug}}}{\bar{w}_{M,\mathrm{LS}}} + \ln\frac{1 - \chi_{M,\mathrm{aug}}}{1 - \chi_{M,\mathrm{LS}}}, \qquad M \in \{K, G\},$$
   where $\chi_M = M_{\mathrm{na}}/M_{\mathrm{aff}}$ is the exact nonaffine fraction and $\bar{w}_M$ is the per-contact Born stiffness weight determined by $P(Z, \sigma)$.
   - For the **bulk modulus $K$**, newly jammed small-sphere and large–small interstitial contacts increase $Z_{\mathrm{act}}$ substantially ($\Delta\ln Z_{\mathrm{act}} = +0.173$ to $+0.354$) while **diluting** the mean per-contact Born stiffness $\bar{w}_K$ at high dispersity ($\Delta\ln\bar{w}_K = -0.148$ at $\Delta=0.45$, $-0.363$ at $\Delta=0.50$), while nonaffine bulk suppression ($\chi_K$ cut by $35\%\text{--}44\%$, $\Delta\ln(1-\chi_K) = +0.088$ to $+0.108$) and higher $\rho$ combine to yield a net $1.18\times\text{--}1.53\times$ gain at $\Delta\phi = 10^{-3}$.
   - For the **shear modulus $G$**, plain `LS` and even `LS+SWAP` (without TDOF) remain marginally isostatic at jamming ($\Delta Z_{\mathrm{bb}} \to 0$, $\chi_G = 0.940\text{--}0.976$), so nonaffine relaxation cancels nearly $100\%$ of the Born shear modulus ($G/K \propto \Delta\phi^{1/2} \to 0$). By freezing in a finite hyperstatic excess $\Delta Z_{\mathrm{bb}} \approx 0.56\text{--}0.74$ and $3.3\times\text{--}4.6\times$ more states of self-stress ($N_{\mathrm{SS}} = \frac{1}{2}N_{\mathrm{bb}}\Delta Z_{\mathrm{bb}} + 3$), `LS+SWAP+TDOF` slashes $\chi_G$ to $0.771\text{--}0.804$, accounting for **$85\%\text{--}94\%$** of the total shear log-gain and amplifying $G$ by **$5.35\times\text{--}13.04\times$** (Hertzian) and **$4.53\times\text{--}8.80\times$** (Harmonic) at $\Delta\phi = 10^{-3}$, with $G/K \approx 0.12\text{--}0.16$ remaining finite right down to jamming. Crucially, even compared against overcompressed `LS-match-Z` (which carries *higher* $Z_{\mathrm{bb}}$ and $N_{\mathrm{SS}}$), `LS+SWAP+TDOF` STILL achieves strictly higher $G/K$ (`0.137–0.162` vs. `0.104–0.122`), strictly lower $\chi_G$, and strictly smaller $v_{\mathrm{na}}^{\mathrm{rms}}$ across all $\Delta$, while the $<9\%$ large-$Z$ tail ($Z_i > 12$) carries **$51.9\%$ of $K_{\mathrm{aff}}$ and $52.5\%$ of $G_{\mathrm{aff}}$** at $\Delta = 0.50$.

4. **Nonaffine Mobility Stratification, Self-Stress Buffering, and Asymmetric Departure from Linear Response under Shear vs. Compression (Theorem 4).**
   We derive the exact equilibrium-matrix self-stress redundancy $r_e = (P_{\mathrm{SS}})_{ee} \in [0, 1]$ ($\sum_{e=1}^{N_c} r_e = N_{\mathrm{SS}}$) and the exact linear contact-overlap rate $\dot{\delta}_{ij} = -\mathbf{n}_{ij}\cdot(\dot{\mathbf{r}}_{ij}^{\mathrm{aff}} + \mathbf{v}_{\mathrm{na},i} - \mathbf{v}_{\mathrm{na},j})$. Particle-level nonaffine mobility $\|\mathbf{v}_{\mathrm{na},i}\|$ consistently anti-correlates with $Z_i$ ($\mathrm{Corr} \in [-0.319, -0.281]$) and $\sigma_i$ ($[-0.287, -0.238]$): low-coordination small spheres ($Z_i = 4, 5$) undergo large nonaffine displacements, whereas the enhanced large-$Z$ tail ($Z_i > 12$) moves nearly affinely. Under **quasistatic simple shear**, affine loading opens half of all contacts; in isostatic `LS`, large nonaffine velocities and tiny $N_{\mathrm{SS}}$ cause $10\%$ departure from linearity after just $1.7\text{--}7.0$ broken contacts ($\gamma_{\mathrm{nl},10} = 1.0\times 10^{-5}\text{--}5.4\times 10^{-4}$) and plastic yielding at $\gamma_y = 1.5\text{--}4.3\times 10^{-3}$, whereas hyperstatic `LS+SWAP+TDOF` buffers **$33.7\text{--}48.3$ broken contacts** before $10\%$ departure ($\gamma_{\mathrm{nl},10} = 1.17\text{--}1.87\times 10^{-3}$), pushes catastrophic yielding beyond $\gamma_y > 3.0\times 10^{-2}$, and amplifies shear strength $\sigma_y$ by **$21\times\text{--}107\times$** (Hertzian) and **$12\times\text{--}40\times$** (Harmonic). Under **isotropic compression**, affine loading closes all contacts, yielding **opposite-sign stiffening**: Hertzian `LS+SWAP+TDOF` tracks pure affine Hertzian stiffening ($\mathcal{D}_{\mathrm{comp}}(10^{-3}) = +0.159\text{ to }+0.169$ vs. analytic $+\frac{1}{4}\phi_0 \varepsilon_V/\Delta\phi_0 \approx +0.175$) with $2.6\times\text{--}3.9\times$ smaller $D_{\mathrm{na}}$ and $3.6\times\text{--}14.6\times$ fewer broken contacts than `LS`, while Harmonic compression (zero intrinsic bond nonlinearity) cleanly separates smooth linear elasticity up to $\varepsilon_{\mathrm{nl},10} = 6.75\text{--}10.0\times 10^{-3}$ in `LS+SWAP+TDOF` from violent nonaffine buckling softening ($\varepsilon_{\mathrm{nl},10} = 1.33\text{--}2.50\times 10^{-3}$, up to $13.5\times$ larger $D_{\mathrm{na}}$) in plain `LS`.

---

## 1. Model, Size Distribution, and Jamming Protocols

Following Hoy (2025) [`arXiv:2506.16521`], we study $N$ three-dimensional frictionless spheres in a cubic periodic box of side $L$ and volume $V = L^3$, with initial diameters drawn from the truncated inverse-cubic distribution
$$P_{\mathcal{R}}(\sigma) = \frac{2}{\mathcal{R} - \mathcal{R}^{-1}}\,\sigma^{-3}, \qquad \sigma \in [\sigma_{\min}, \mathcal{R}\sigma_{\min}], \qquad \mathcal{R} = \frac{\sigma_{\max}}{\sigma_{\min}} \ge 1.$$
Writing $u = \sigma/\sigma_{\min} \in [1, \mathcal{R}]$ with normalized density $p(u) = \frac{2}{1-\mathcal{R}^{-2}} u^{-3}$, the exact first three moments are
$$\langle u \rangle = \frac{2\mathcal{R}}{\mathcal{R}+1}, \qquad \langle u^2 \rangle = \frac{2\mathcal{R}^2 \ln\mathcal{R}}{\mathcal{R}^2 - 1}, \qquad \langle u^3 \rangle = \frac{2\mathcal{R}^2}{\mathcal{R}+1},$$
yielding the exact scale-invariant relative diameter standard deviation
$$\Delta(\mathcal{R}) \equiv \frac{\sqrt{\langle \sigma^2 \rangle - \langle \sigma \rangle^2}}{\langle \sigma \rangle} = \sqrt{\frac{\mathcal{R} + 1}{2(\mathcal{R} - 1)}\ln\mathcal{R} - 1}.$$
We examine four dispersities spanning the full requested interval $\Delta \in \{0.25, 0.35, 0.45, 0.50\}$, corresponding to exact $\mathcal{R} \in \{2.3904, 3.4124, 4.9077, 5.9064\}$. All lengths are rescaled to $\langle \sigma \rangle = 1$ prior to mechanical evaluation.

### Five Controlled Ensembles at Matched $\Delta$
To rigorously isolate the geometric and mechanical effects of SWAP, late transient diameter adjustments (TDOF), global packing fraction $\phi$, and mean coordination $\langle Z \rangle$, we construct five paired ensembles from identical initial realizations:
1. **`LS` (Plain Lubachevsky–Stillinger-like growth):** Hard-sphere Monte Carlo translations + uniform diameter inflation $\sigma_i \to \sigma_i(1 + \min(\alpha \tilde{\mathcal{G}}, \Gamma_{\max}))$ at fixed $P_{\mathcal{R}}(\sigma)$, followed by fixed-radius soft-sphere bisection (FIRE 2.0) to exact mechanical jamming $\phi_J^{\mathrm{LS}}$ ($P_{\mathrm{harm}} = 10^{-5}$, $\|\mathbf{F}\|_\infty < 10^{-13}$).
2. **`LS+SWAP` (Ablation without TDOF):** Identical Stage 1 growth augmented with $N$ random pair diameter-swap attempts per cycle, followed by fixed-radius jamming $\phi_J^{\mathrm{SWAP}}$.
3. **`LS+SWAP+TDOF` (Augmented protocol):** Starts from Stage 1 `LS+SWAP`, applies late individual hard-sphere rattler growth $\sigma_i \to \sigma_i(1 + \frac{1}{2}\mathcal{G}_i)$ (closing interstitial pores without altering the rigid backbone, as in Hoy Sec. II), followed by late volume-conserving tethered TDOF minimization (Hagh et al. 2022 [`arXiv:2105.10846`], allowing bounded transient diameter breathing $|\delta R_i|/R_i^{(0)} \le 0.018$, $\kappa_R = 4.0\times 10^{-3}$) and a final Morse–Corwin inscribed-sphere rattler-closing step for any residual $Z_i < 4$ particle. All particle radii $\{R_i\}$ are then **permanently frozen** and the configuration is brought to exact fixed-radius mechanical jamming $\phi_J^{\mathrm{aug}}$ under the exact same repulsive contact law. This reproduces all signatures of Hoy (2025): $+3.6\%\text{ to }+5.9\%$ $\phi_J$ gain, hyperstatic $Z \approx 6.5\text{--}6.75$, $76\%\text{--}99\%$ rattler suppression, enhanced large-$Z$ tail ($1.5\times\text{--}3.2\times$ higher $f_{Z>12}$), and minimal perturbation to $P(\sigma)$ ($\Delta_{\mathrm{fin}}$ shifts by $\le 0.023$).
4. **`LS-match-phi` (Matched-$\phi$ control):** Plain `LS` isotropically compressed and FIRE-relaxed under the same Hertzian contact law to the **exact** packing fraction $\phi = \phi_J^{\mathrm{aug}}$.
5. **`LS-match-Z` (Matched-$\langle Z \rangle$ control):** Plain `LS` isotropically compressed and FIRE-relaxed under the same Hertzian contact law until its all-particle mean contact count $\langle Z \rangle$ matches `LS+SWAP+TDOF` identically.

### Identical Repulsive Contact Laws
For all mechanical comparisons (Suites 4 and 5), every ensemble uses the **exact same purely repulsive pair potential**:
- **Primary law — Hertzian (Hoy 2025 Eq. 4):**
  $$U_{\mathrm{Hertz}}(r_{ij}) = \frac{2\varepsilon}{5} R_{ij}^{1/2} (\sigma_{ij} - r_{ij})^{5/2} \Theta(\sigma_{ij} - r_{ij}), \qquad R_{ij} = \frac{\sigma_i \sigma_j}{4\sigma_{ij}} = \frac{R_i R_j}{R_i + R_j}, \quad \sigma_{ij} = R_i + R_j.$$
- **Cross-check law — Harmonic (Hookean):**
  $$U_{\mathrm{Harm}}(r_{ij}) = \frac{\varepsilon}{2} \left(1 - \frac{r_{ij}}{\sigma_{ij}}\right)^2 \Theta(\sigma_{ij} - r_{ij}).$$
Comparing Hertzian ($\alpha = 5/2$, nonlinear single-contact stiffness $k_{ij} \propto \delta_{ij}^{1/2}$) against Harmonic ($\alpha = 2$, constant single-contact stiffness $k_{ij} = \sigma_{ij}^{-2}$) cleanly decouples intrinsic single-bond nonlinearity from geometric/contact-network nonlinearity.

---

## 2. Analytical Theory

### Theorem 1 (Pair-Correlation Smearing and Volume-Weight Blindness at High Dispersity)

**Statement.** For the truncated distribution $P_{\mathcal{R}}(\sigma) \propto \sigma^{-3}$ on $[\sigma_{\min}, \mathcal{R}\sigma_{\min}]$:
1. The exact cumulative solid-volume fraction carried by the smallest number-quantile $q \in [0, 1]$ of spheres is
   $$F_V(q; \mathcal{R}) = \frac{\left[1 - q(1 - \mathcal{R}^{-2})\right]^{-1/2} - 1}{\mathcal{R} - 1}.$$
   In particular, for the smallest half of all particles ($q = 1/2$),
   $$F_V\!\left(\tfrac{1}{2}; \mathcal{R}\right) = \frac{\sqrt{2/(1 + \mathcal{R}^{-2})} - 1}{\mathcal{R} - 1} \sim \frac{\sqrt{2}-1}{\mathcal{R}} \quad (\mathcal{R} \gg 1).$$
2. The pairwise contact distance $\sigma_{ij} = (\sigma_i + \sigma_j)/2$ for independent draws has exact coefficient of variation $\mathrm{CV}(\sigma_{ij}) = \Delta/\sqrt{2}$ and support span ratio $\mathcal{R}$. Consequently, the unrescaled radial distribution function
   $$g(r) = \iint P_{\mathcal{R}}(\sigma_1) P_{\mathcal{R}}(\sigma_2)\, g_{\mathrm{cond}}(r / \sigma_{12} \mid \sigma_1, \sigma_2)\, d\sigma_1 d\sigma_2$$
   is a broad scale-mixture convolution whose kernel width ($\Delta/\sqrt{2} \in [0.177, 0.354]$) exceeds the first-to-second shell separation, damping shell oscillations in both $g(r)$ and its Fourier transform $S(q)$.

**Proof.** The number CDF of $u = \sigma/\sigma_{\min}$ is $q(u) = \int_1^u \frac{2}{1-\mathcal{R}^{-2}} s^{-3} ds = \frac{1 - u^{-2}}{1 - \mathcal{R}^{-2}}$, inverting to $u(q) = [1 - q(1-\mathcal{R}^{-2})]^{-1/2}$. The solid-volume integrand is $u^3 p(u) = \frac{2}{1-\mathcal{R}^{-2}}$ (a constant independent of $u$!). Hence the total volume integral is proportional to $\int_1^{\mathcal{R}} du = \mathcal{R} - 1$, while the integral over $[1, u(q)]$ is $u(q) - 1$, giving $F_V(q; \mathcal{R}) = (u(q)-1)/(\mathcal{R}-1)$ identically. Substituting $q = 1/2$ yields $u(1/2) = \sqrt{2/(1+\mathcal{R}^{-2})}$, evaluating to $F_V(1/2) = 21.91\%$ ($\Delta=0.25$), $14.80\%$ ($\Delta=0.35$), $9.87\%$ ($\Delta=0.45$), and $8.04\%$ ($\Delta=0.50$). For part (2), $\mathrm{Var}(\sigma_{ij}) = \frac{1}{4}(\mathrm{Var}(\sigma_i)+\mathrm{Var}(\sigma_j)) = \frac{1}{2}\mathrm{Var}(\sigma)$ while $\mathbb{E}[\sigma_{ij}] = \langle\sigma\rangle$, so $\mathrm{CV}(\sigma_{ij}) = \Delta/\sqrt{2}$. $\square$

---

### Theorem 2 (Exact Radical-Voronoi Volume-Partition Identity and Multi-Scale Caging Order Strictly Beyond $(\phi, \langle Z \rangle)$)

**Definition.** For any 3D sphere configuration $\{\mathbf{r}_i, R_i\}_{i=1}^N$ in $\mathbb{T}^3_L = [0, L)^3$, the **Radical-Voronoi (Laguerre power) cell** of sphere $i$ is the convex polytope
$$\mathcal{V}_i^{\mathrm{rad}} = \left\{\mathbf{x} \in \mathbb{T}^3_L : \|\mathbf{x} - \mathbf{r}_i\|^2 - R_i^2 \le \|\mathbf{x} - \mathbf{r}_j\|^2 - R_j^2 \;\;\forall j \ne i\right\},$$
with volume $V_i^{\mathrm{rad}} = \mathrm{Vol}(\mathcal{V}_i^{\mathrm{rad}})$, surface area $A_i^{\mathrm{rad}}$, nominal sphere volume $v_i = \frac{4\pi}{3} R_i^3$, local packing efficiency $\phi_i^{\mathrm{rad}} = v_i / V_i^{\mathrm{rad}}$, and local log-clearance $\eta_i = \frac{1}{3}\ln(V_i^{\mathrm{rad}}/v_i) = -\frac{1}{3}\ln\phi_i^{\mathrm{rad}}$.

**Statement.** Because $\{\mathcal{V}_i^{\mathrm{rad}}\}_{i=1}^N$ partitions $\mathbb{T}^3_L$ exactly ($\sum_{i=1}^N V_i^{\mathrm{rad}} = V$ identically, whether spheres are non-overlapping or weakly overlapping), the global nominal packing fraction $\phi = V^{-1}\sum_{i=1}^N v_i$ satisfies
$$\frac{1}{\phi} = \frac{\sum_{i=1}^N v_i (1/\phi_i^{\mathrm{rad}})}{\sum_{i=1}^N v_i} = \left\langle \frac{1}{\phi_i^{\mathrm{rad}}} \right\rangle_{\mathrm{vol}}.$$
Consequently, the **Radical-Voronoi Volume-Weight Heterogeneity Gap** $\Psi_{\mathrm{het}}$ obeys the exact algebraic covariance identity:
$$\Psi_{\mathrm{het}} \equiv \phi \left\langle \frac{1}{\phi_i^{\mathrm{rad}}} \right\rangle_N - 1 = -\frac{\phi}{\langle \sigma_i^3 \rangle_N}\,\mathrm{Cov}_N\!\left(\sigma_i^3, \frac{1}{\phi_i^{\mathrm{rad}}}\right).$$

**Proof.** Writing $w_i^{\mathrm{vol}} = v_i / \sum_k v_k = \sigma_i^3 / (N\langle \sigma^3 \rangle_N)$, we have
$$\frac{1}{\phi} = \frac{1}{N\langle \sigma^3 \rangle_N}\sum_{i=1}^N \sigma_i^3 \frac{1}{\phi_i^{\mathrm{rad}}} = \left\langle \frac{1}{\phi_i^{\mathrm{rad}}} \right\rangle_N + \frac{1}{\langle \sigma^3 \rangle_N}\,\mathrm{Cov}_N\!\left(\sigma_i^3, \frac{1}{\phi_i^{\mathrm{rad}}}\right).$$
Multiplying both sides by $\phi$ and rearranging yields $\phi \langle 1/\phi_i^{\mathrm{rad}} \rangle_N - 1 = -(\phi/\langle\sigma^3\rangle_N)\,\mathrm{Cov}_N(\sigma_i^3, 1/\phi_i^{\mathrm{rad}})$ identically. $\square$

**Physical Meaning Beyond $(\phi, \langle Z \rangle)$.**
- $\Psi_{\mathrm{het}} = 0$ if and only if local cage packing efficiency $\phi_i^{\mathrm{rad}}$ is completely uncorrelated with sphere volume $\sigma_i^3$ (**scale-invariant multi-scale caging**).
- $\Psi_{\mathrm{het}} > 0$ quantifies precisely the excess free volume trapped in oversized interstitial cages around small spheres ($\mathrm{Cov}(\sigma_i^3, 1/\phi_i^{\mathrm{rad}}) < 0$) that global $\phi$ systematically hides via Theorem 1's $\sigma_i^3$ volume weighting.
- Crucially, $\Psi_{\mathrm{het}}$ and its companions are **100% geometric and cutoff-free** (requiring no contact threshold $C$). Together they decompose into two complementary axes of structural order beyond $(\phi, \langle Z \rangle)$:
  1. **Local polyhedral regularity** — the Radical-Voronoi cell isoperimetric sphericity $\Psi_{\mathrm{iso}} = \langle 36\pi (V_i^{\mathrm{rad}})^2 / (A_i^{\mathrm{rad}})^3 \rangle_N$, which is strictly invariant under uniform isotropic rescaling and nearly invariant under isotropic overcompression of plain `LS` ($|\Delta\Psi_{\mathrm{iso}}| \le 0.0013$ across `LS`, `LS-match-phi`, and `LS-match-Z`), thereby cleanly isolating SWAP+TDOF spatial annealing orthogonal to $(\phi, \langle Z \rangle)$;
  2. **Multi-scale Apollonian cage closure** — $\Psi_{\mathrm{het}}$, log-clearance dispersion $\Psi_\eta = \mathrm{Std}(\eta_i)$, scale slope $\beta_{\eta\sigma} = -\mathrm{Cov}(\eta_i, \ln\sigma_i)/\mathrm{Var}(\ln\sigma_i)$, the exact **Morse–Corwin maximum inscribed-sphere log-clearance** $\Psi_{\mathrm{ins}} = \langle \ln(R_i^{\mathrm{ins}}/R_i) \rangle_N$ (where $R_i^{\mathrm{ins}} = \max \{R : \exists \mathbf{c} \in \mathbb{R}^3,\; \mathbf{u}_f\cdot\mathbf{c} + R \le d_f\;\forall f \in \mathcal{F}(\mathcal{V}_i^{\mathrm{rad}})\}$ [Morse & Corwin 2023, `arXiv:2309.16484`]), the mean 4th-neighbor gap $\Psi_{\mathrm{4gap}}$, and the area-weighted radical-face gap $\bar{g}_{\mathrm{RV}}$. Even compressing plain `LS` to identical $\phi$ (`LS-match-phi`) or identical $\langle Z \rangle$ (`LS-match-Z`) leaves small spheres disproportionately trapped in irregular, under-filled interstitial pores while overcompressing the big-sphere backbone, preserving a large separation in both $\Psi_{\mathrm{iso}}$ and $(\Psi_{\mathrm{ins}}, \Psi_{\mathrm{4gap}}, \Psi_{\mathrm{het}}, \Psi_\eta)$.

---

### Theorem 3 (Exact Prestress-Inclusive Affine–Nonaffine Elastic Moduli, Four-Factor Log-Decomposition, and Hyperstatic Nonaffine Suppression)

Consider any mechanically equilibrated soft-sphere configuration ($\nabla_i U = \mathbf{0}$) with active load-bearing backbone $\mathcal{B}$ ($N_{\mathrm{bb}}$ spheres, $N_c$ active contacts $e = (i,j)$ with unit vector $\mathbf{n}_{ij} = (\mathbf{r}_i-\mathbf{r}_j)/r_{ij}$, repulsive force $f_{ij} = -U'_{ij}(r_{ij}) > 0$, bond stiffness $k_{ij} = U''_{ij}(r_{ij}) > 0$, and prestress $t_{ij} = -f_{ij}/r_{ij} < 0$).

1. **Exact Prestress-Inclusive Moduli Identities.** Under isotropic dilation $L(\epsilon) = L_0 e^\epsilon$ ($V(\epsilon) = V_0 e^{3\epsilon}$) and Lees–Edwards simple shear $\mathbf{r}_{ij}(\gamma) = (\mathbf{I} + \gamma \mathbf{e}_\alpha \mathbf{e}_\beta^T)\mathbf{r}_{ij}$, differentiating $P(\epsilon) = -\frac{1}{3V(\epsilon)}\frac{dU_{\mathrm{eq}}}{d\epsilon}$ and $\sigma_{\alpha\beta}(\gamma) = \frac{1}{V}\frac{dU_{\mathrm{eq}}}{d\gamma}$ along the mechanical equilibrium manifold $\nabla U(\mathbf{r}_{\mathrm{eq}}(\lambda), \lambda) = \mathbf{0}$ yields the exact identities (Maloney & Lemaître 2006 [`cond-mat/0510677`], Zaccone & Scossa-Romano 2011 [`arXiv:1102.0162`]):
   $$K \equiv -V\frac{dP}{dV} = K_{\mathrm{aff}} - K_{\mathrm{na}}, \qquad G^{(\alpha\beta)} \equiv \frac{d\sigma_{\alpha\beta}}{d\gamma} = G_{\mathrm{aff}}^{(\alpha\beta)} - G_{\mathrm{na}}^{(\alpha\beta)},$$
   with exact Born (affine) and spectral nonaffine terms:
   $$K_{\mathrm{aff}} = \frac{1}{9V}\sum_{e \in \mathcal{B}} \left(k_e r_e^2 + 2 f_e r_e\right), \qquad K_{\mathrm{na}} = \frac{1}{9V} \boldsymbol{\Xi}_{\mathrm{vol}}^T \mathcal{H}^+ \boldsymbol{\Xi}_{\mathrm{vol}} = \frac{1}{9V}\sum_{m=1}^{3N_{\mathrm{bb}}-3} \frac{|\boldsymbol{\Xi}_{\mathrm{vol}}\cdot\mathbf{u}_m|^2}{\lambda_m},$$
   $$G_{\mathrm{aff}}^{(\alpha\beta)} = \frac{1}{V}\sum_{e \in \mathcal{B}} \left[k_e r_e^2 n_{e,\alpha}^2 n_{e,\beta}^2 - f_e r_e n_{e,\beta}^2 (1 - n_{e,\alpha}^2)\right], \qquad G_{\mathrm{na}}^{(\alpha\beta)} = \frac{1}{V}\sum_{m=1}^{3N_{\mathrm{bb}}-3} \frac{|\boldsymbol{\Xi}^{(\alpha\beta)}\cdot\mathbf{u}_m|^2}{\lambda_m},$$
   where $\mathcal{H}_{ij} = -[k_{ij}\mathbf{n}_{ij}\mathbf{n}_{ij}^T + t_{ij}(\mathbf{I}_3 - \mathbf{n}_{ij}\mathbf{n}_{ij}^T)]$ ($i \ne j$), $\mathcal{H}_{ii} = -\sum_{j\ne i}\mathcal{H}_{ij}$, and the affine mismatch force vectors are
   $$\Xi_{i,\mu}^{\mathrm{vol}} = -\sum_{j\in\partial i} k_{ij} r_{ij} n_{ij,\mu}, \qquad \Xi_{i,\mu}^{(\alpha\beta)} = -\sum_{j\in\partial i}\left[(k_{ij} r_{ij} + f_{ij}) n_{ij,\mu} n_{ij,\alpha} n_{ij,\beta} - f_{ij}\delta_{\mu\alpha} n_{ij,\beta}\right].$$
   (Remark: the $+2 f_e r_e$ term in $K_{\mathrm{aff}}$ captures the exact $-V dP/dV$ Cauchy prestress derivative, matching finite-difference compression to $<10^{-7}$ at arbitrary pressure; the nonaffine modulus $M_{\mathrm{na}}$ is strictly invariant to particle masses $m_i$.)

2. **Exact Four-Factor Log-Decomposition and Coordination-Size Covariance.** Let $\rho = N/V$, let $Z_{\mathrm{act}} = 2N_c / N = (1 - f_{\mathrm{ratt}}) Z_{\mathrm{bb}}$ be the active load-bearing contacts per total sphere, let $\bar{w}_M \equiv M_{\mathrm{aff}} V / N_c$ be the mean Born stiffness per active contact, and let $\chi_M \equiv M_{\mathrm{na}}/M_{\mathrm{aff}} \in [0, 1)$ be the nonaffine reduction fraction. Then $M = \frac{1}{2}\rho Z_{\mathrm{act}} \bar{w}_M (1 - \chi_M)$ identically, yielding the exact additive four-factor decomposition:
   $$\ln\frac{M_{\mathrm{aug}}}{M_{\mathrm{LS}}} = \underbrace{\ln\frac{\rho_{\mathrm{aug}}}{\rho_{\mathrm{LS}}}}_{\text{density}} + \underbrace{\ln\frac{Z_{\mathrm{act},\mathrm{aug}}}{Z_{\mathrm{act},\mathrm{LS}}}}_{\text{active contact count}} + \underbrace{\ln\frac{\bar{w}_{M,\mathrm{aug}}}{\bar{w}_{M,\mathrm{LS}}}}_{P(Z,\sigma)\text{ stiffness weight}} + \underbrace{\ln\frac{1 - \chi_{M,\mathrm{aug}}}{1 - \chi_{M,\mathrm{LS}}}}_{\text{nonaffine suppression}}.$$
   Furthermore, partitioning $M_{\mathrm{aff}} = \sum_{i\in\mathcal{B}} w_{M,i} = \sum_{i\in\mathcal{B}} Z_i (w_{M,i}/Z_i)$ gives the exact particle-level covariance decomposition
   $$M_{\mathrm{aff}} = N_{\mathrm{bb}}\Bigl[\langle Z_i \rangle_{\mathcal{B}} \langle w_{M,i}/Z_i \rangle_{\mathcal{B}} + \mathrm{Cov}_{\mathcal{B}}(Z_i, w_{M,i}/Z_i)\Bigr].$$

3. **Maxwell–TDOF Hyperstaticity Scaling for Hertzian vs. Harmonic Contact Laws.**
   When $f_{\mathrm{rad}}^{\mathrm{eff}} N$ transient diameter degrees of freedom participate during Stage 2 before freezing, Maxwell constraint counting gives $N_c \approx d N_{\mathrm{bb}} + f_{\mathrm{rad}}^{\mathrm{eff}} N_{\mathrm{bb}}$, freezing in a finite hyperstatic excess $\Delta Z_0 = Z_{\mathrm{bb}}(\phi_J^+) - 2d \approx 2 f_{\mathrm{rad}}^{\mathrm{eff}} \approx 0.5\text{--}0.7$ right at jamming (Brito, Lerner & Wyart 2018 [`arXiv:1801.03796`]; Hagh et al. 2022 [`arXiv:2105.10846`]). For any repulsive law $U \propto \delta^\alpha$ ($k \sim \Delta\phi^{\alpha-2}$):
   - In **isostatic `LS`** ($\Delta Z_{\mathrm{bb}} \sim \Delta\phi^{1/2}$): $K \sim \Delta\phi^{\alpha-2}$, whereas $1 - \chi_G \sim \Delta Z_{\mathrm{bb}} \sim \Delta\phi^{1/2} \to 0$, so $G/K \sim \Delta\phi^{1/2} \to 0$ (Harmonic: $G \sim \Delta\phi^{1/2} \to 0$; Hertzian: $K \sim \Delta\phi^{1/2}$, $G \sim \Delta\phi^1$).
   - In **hyperstatic `LS+SWAP+TDOF`** ($\Delta Z_{\mathrm{bb}} = \Delta Z_0 + c\,\Delta\phi^{1/2}$ with $\Delta Z_0 > 0$): the vibrational density of states acquires a finite gap $\omega^* \propto \Delta Z_0$, bounding $\chi_G$ strictly below $1$ as $\Delta\phi \to 0^+$. Hence **$G/K$ approaches a finite positive constant as $\Delta\phi \to 0^+$** for BOTH potentials (Harmonic: $G(\phi_J^+) > 0$; Hertzian: $G \sim \Delta\phi^{1/2}$ with the same scaling exponent as $K$, so $G_{\mathrm{aug}}/G_{\mathrm{LS}} \sim \Delta\phi^{-1/2}$ diverges toward jamming!).

---

### Theorem 4 (Self-Stress Redundancy Projector, Nonaffine Mobility Stratification, and Shear vs. Compression Nonlinear Asymmetry)

Let $\mathcal{S} \in \mathbb{R}^{3N_{\mathrm{bb}} \times N_c}$ be the backbone equilibrium matrix with columns $\mathbf{s}_e$ placing $+\mathbf{n}_{ij}$ at $i$ and $-\mathbf{n}_{ij}$ at $j$.

1. **Exact Bond-Level Self-Stress Redundancy.** By the Maxwell–Calladine index theorem, the space of independent states of self-stress $\ker(\mathcal{S})$ has exact dimension $N_{\mathrm{SS}} = N_c - \mathrm{rank}(\mathcal{S}) = \frac{1}{2}N_{\mathrm{bb}}\Delta Z_{\mathrm{bb}} + 3$ (when no floppy backbone modes exist). Let $\{\mu_k, \mathbf{u}_k\}_{k=1}^r$ ($r = \mathrm{rank}(\mathcal{S})$) be the positive eigenpairs of $\mathcal{S}\mathcal{S}^T$. Then the orthogonal projector $P_{\mathrm{SS}}$ onto $\ker(\mathcal{S})$ has exact diagonal entries (bond redundancies)
   $$r_e \equiv (P_{\mathrm{SS}})_{ee} = 1 - \sum_{k=1}^r \frac{(\mathbf{u}_k^T \mathbf{s}_e)^2}{\mu_k} \in [0, 1], \qquad \sum_{e=1}^{N_c} r_e = N_{\mathrm{SS}}.$$
   A contact with $r_e \ll 1$ is nearly critical (removing it creates a soft/floppy mode), whereas a contact with $r_e = O(\Delta Z_{\mathrm{bb}} / (2 Z_{\mathrm{bb}}))$ is elastically buffered by self-stress redistribution.

2. **Linear Contact-Overlap Rate & Shear–Compression Asymmetry.** Under an infinitesimal deformation with affine bond stretch rate $\dot{r}_e^{\mathrm{aff}}$ and exact nonaffine velocity $\mathbf{v}_{\mathrm{na}} = \mathcal{H}^+ \boldsymbol{\Xi}$, each active contact's overlap $\delta_e = \sigma_e - r_e > 0$ evolves at rate
   $$\dot{\delta}_e = -\dot{r}_e^{\mathrm{aff}} - \mathbf{n}_e \cdot (\mathbf{v}_{\mathrm{na}, i} - \mathbf{v}_{\mathrm{na}, j}).$$
   - Under **simple shear** ($\dot{r}_e^{\mathrm{aff}} = r_e n_{e,x} n_{e,y}$), half of all contacts are stretched affinely; linear first contact breaking occurs at $\gamma_{\mathrm{break}}^{\mathrm{lin}} = \min_{\dot{\delta}_e < 0} [\delta_e / (-\dot{\delta}_e)]$. In isostatic `LS`, huge nonaffine velocities $\|\mathbf{v}_{\mathrm{na}}\| \sim \Delta Z_{\mathrm{bb}}^{-1/2}$ (concentrated on low-$Z_i$ small spheres) accelerate contact opening and, because $N_{\mathrm{SS}} \sim O(1)$, even 1–2 broken contacts trigger sharp modulus softening ($\gamma_{\mathrm{nl},10}$) and plastic stress drops ($\gamma_y$). In hyperstatic `LS+SWAP+TDOF`, suppressed $\|\mathbf{v}_{\mathrm{na}}\|$ and $N_{\mathrm{SS}} \sim 0.3 N_{\mathrm{bb}}$ redundant self-stress states buffer many contact breaks before $10\%$ departure from linear elasticity.
   - Under **isotropic compression** ($\varepsilon_V = -\ln(V/V_0) > 0$, $\dot{r}_e^{\mathrm{aff}} = -r_e/3 < 0$), affine motion **closes** every contact ($\dot{\delta}_e^{\mathrm{aff}} > 0$). Thus departure from linearity is dominated by **stiffening** ($\mathcal{D}_{\mathrm{comp}} = K_{\mathrm{sec}}/K_0 - 1 > 0$) arising from two separable mechanisms: (a) intrinsic Hertzian bond curvature, which for $P \propto (\Delta\phi)^{3/2}$ predicts $\mathcal{D}_{\mathrm{comp}}^{\mathrm{Hertz,aff}}(\varepsilon_V) \approx +\frac{1}{4}\frac{\phi_0 \varepsilon_V}{\Delta\phi_0}$, and (b) contact-making cascades ($N_{\mathrm{made}} \gg N_{\mathrm{broke}}$) as near-contact gaps close, which are isolated cleanly by the Harmonic contact law (zero intrinsic bond curvature) and are much stronger in plain `LS` due to its large population of loose small-sphere interstitial pores.

---

## 3. Quantitative Verification Results

All results below are reproduced verbatim by the self-contained verification engine `verify_all.py` (108 independent 3D packings across $N = 256$ and $N = 512$, 64 overcompression-scaling points, 8 matched-pressure points, 6 verification suites; full output recorded in `verification_output.txt`, verdict `"all_passed": true`).

### 3.1 Suite 1: Machine-Precision Mathematical & Algorithmic Identities

| Identity Verified | Unit-Test / Reference Residual | Max Residual Across 108 Packings |
|---|---:|---:|
| 3D Radical-Voronoi volume partition $\bigl|\sum_i V_i^{\mathrm{rad}}/V - 1\bigr|$ | `0.000e+00` | `1.221e-15` |
| Exact covariance identity $\Psi_{\mathrm{het}} = -(\phi/\langle\sigma^3\rangle_N)\mathrm{Cov}_N(\sigma_i^3, 1/\phi_i^{\mathrm{rad}})$ | `1.987e-16` | `1.918e-15` |
| Hertzian Hessian $(K, G)$ vs. finite-difference AQS slopes (`relK`, `relG`) | `3.382e-08`, `8.552e-07` | — |
| Harmonic Hessian $(K, G)$ vs. finite-difference AQS slopes (`relK`, `relG`) | `1.126e-08`, `6.008e-07` | — |
| Equilibrium-matrix self-stress trace identity $\bigl|\sum_e r_e - N_{\mathrm{SS}}\bigr|$ (Hertz / Harm) | `3.451e-13` / `4.635e-13` | — |

### 3.2 Suite 2: Five-Ensemble Reproduction of Hoy (2025) Across $\Delta \in [0.25, 0.50]$ ($N = 256$, 5 seeds/protocol)

| $\Delta$ | Protocol | $\phi_J$ | $Z_{\mathrm{all}}$ | $Z_{\mathrm{bb}}$ | $f_{\mathrm{ratt}}$ | $f_{Z>12}$ | $\Delta_{\mathrm{fin}}$ | $\Psi_{\mathrm{het}}$ | $\Psi_\eta$ | $\beta_{\eta\sigma}$ | $\Psi_{\mathrm{ins}}$ | $\Psi_{\mathrm{iso}}$ | $\bar{g}_{\mathrm{RV}}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | `LS` | 0.6574 | 5.777 | 6.136 | 0.0813 | 0.0141 | 0.2501 | 0.1165 | 0.0526 | 0.2058 | 0.0015 | 0.6927 | 0.0446 |
| 0.25 | `LS+SWAP` | 0.6928 | 6.019 | 6.171 | 0.0539 | 0.0273 | 0.2501 | 0.1024 | 0.0463 | 0.1833 | 0.0002 | 0.7100 | 0.0329 |
| 0.25 | `LS+SWAP+TDOF` | 0.6964 | 6.750 | 6.751 | 0.0008 | 0.0445 | 0.2473 | 0.0979 | 0.0449 | 0.1793 | 0.0000 | 0.7107 | 0.0306 |
| 0.25 | `LS-match-phi` | 0.6964 | 7.442 | 7.488 | 0.0117 | 0.0625 | 0.2501 | 0.1004 | 0.0465 | 0.1787 | 0.0002 | 0.6939 | 0.0329 |
| 0.25 | `LS-match-Z` | 0.6754 | 6.831 | 6.957 | 0.0258 | 0.0398 | 0.2501 | 0.1087 | 0.0497 | 0.1928 | 0.0005 | 0.6926 | 0.0384 |
| 0.35 | `LS` | 0.6737 | 5.464 | 6.138 | 0.1508 | 0.0437 | 0.3500 | 0.2331 | 0.0717 | 0.2115 | 0.0037 | 0.6690 | 0.0490 |
| 0.35 | `LS+SWAP` | 0.7024 | 5.666 | 6.200 | 0.1430 | 0.0609 | 0.3500 | 0.2101 | 0.0644 | 0.1937 | 0.0011 | 0.6828 | 0.0387 |
| 0.35 | `LS+SWAP+TDOF` | 0.7084 | 6.730 | 6.741 | 0.0117 | 0.0789 | 0.3443 | 0.1959 | 0.0612 | 0.1869 | 0.0000 | 0.6840 | 0.0341 |
| 0.35 | `LS-match-phi` | 0.7084 | 7.080 | 7.277 | 0.0367 | 0.0844 | 0.3500 | 0.2035 | 0.0645 | 0.1872 | 0.0009 | 0.6698 | 0.0362 |
| 0.35 | `LS-match-Z` | 0.6988 | 6.844 | 7.078 | 0.0477 | 0.0750 | 0.3500 | 0.2118 | 0.0665 | 0.1940 | 0.0013 | 0.6696 | 0.0398 |
| 0.45 | `LS` | 0.6928 | 5.097 | 6.131 | 0.2359 | 0.0594 | 0.4508 | 0.3994 | 0.0895 | 0.2196 | 0.0084 | 0.6366 | 0.0544 |
| 0.45 | `LS+SWAP` | 0.7099 | 5.198 | 6.199 | 0.2422 | 0.0609 | 0.4508 | 0.3765 | 0.0844 | 0.2090 | 0.0053 | 0.6485 | 0.0507 |
| 0.45 | `LS+SWAP+TDOF` | 0.7199 | 6.506 | 6.563 | 0.0484 | 0.0906 | 0.4326 | 0.3177 | 0.0739 | 0.1911 | 0.0001 | 0.6550 | 0.0405 |
| 0.45 | `LS-match-phi` | 0.7199 | 6.470 | 7.007 | 0.1047 | 0.0859 | 0.4508 | 0.3642 | 0.0836 | 0.2044 | 0.0041 | 0.6379 | 0.0443 |
| 0.45 | `LS-match-Z` | 0.7258 | 6.739 | 7.134 | 0.0734 | 0.0922 | 0.4508 | 0.3504 | 0.0805 | 0.1963 | 0.0026 | 0.6366 | 0.0416 |
| 0.50 | `LS` | 0.7046 | 4.994 | 6.208 | 0.2773 | 0.0570 | 0.4993 | 0.5021 | 0.1000 | 0.2254 | 0.0107 | 0.6201 | 0.0568 |
| 0.50 | `LS+SWAP` | 0.7173 | 4.797 | 6.178 | 0.3328 | 0.0563 | 0.4993 | 0.4704 | 0.0934 | 0.2139 | 0.0086 | 0.6325 | 0.0549 |
| 0.50 | `LS+SWAP+TDOF` | 0.7296 | 6.533 | 6.638 | 0.0664 | 0.0867 | 0.4766 | 0.3876 | 0.0806 | 0.1938 | 0.0001 | 0.6399 | 0.0421 |
| 0.50 | `LS-match-phi` | 0.7296 | 6.263 | 7.018 | 0.1336 | 0.0891 | 0.4993 | 0.4591 | 0.0938 | 0.2104 | 0.0064 | 0.6205 | 0.0473 |
| 0.50 | `LS-match-Z` | 0.7398 | 6.728 | 7.244 | 0.0938 | 0.0961 | 0.4993 | 0.4404 | 0.0919 | 0.2029 | 0.0046 | 0.6203 | 0.0434 |

**Key Structural Takeaways:**
- `LS+SWAP+TDOF` reproduces every quantitative signature of Hoy (2025): hyperstatic contact count $Z_{\mathrm{all}} = 6.51\text{--}6.75$ ($Z_{\mathrm{bb}} = 6.56\text{--}6.75$), $+3.6\%\text{ to }+5.9\%$ higher $\phi_J$, $76\%\text{--}99\%$ rattler reduction, and a $1.5\times\text{--}3.2\times$ larger high-coordination tail $f_{Z>12}$ while keeping $\Delta_{\mathrm{fin}}$ close to $\Delta$.
- Notably, the `LS+SWAP` ablation reproduces Hoy's high-dispersity **rattler-fraction inversion**: at $\Delta = 0.45$ and $0.50$, SWAP without TDOF packs the large-sphere backbone more densely ($\phi_J$ rises $+1.8\%\text{--}2.5\%$) while leaving *more* small spheres unjammed as rattlers ($f_{\mathrm{ratt}}: 0.236 \to 0.242$ and $0.277 \to 0.333$) and keeping $Z_{\mathrm{bb}} \approx 6.18\text{--}6.20$ marginally isostatic. Thus **TDOF is strictly essential** for both hyperstaticity and small-sphere Apollonian caging.

### 3.3 Suite 3 (Question 1): Failure of $g(r)/S(q)$ vs. Radical-Voronoi Geometric Order Strictly Beyond $(\phi, \langle Z \rangle)$

First, full-profile leave-one-out classification between `LS` and `LS+SWAP+TDOF` confirms Theorem 1 directly:

| $\Delta$ | $g(r)$ rel-$L^2$ | $g(r)$ LOO-AUC | $S(q)$ rel-$L^2$ | $S(q)$ LOO-AUC |
|---:|---:|---:|---:|---:|
| 0.25 | 0.0718 | 0.960 | 0.1080 | 1.000 |
| 0.35 | 0.0552 | 0.600 | 0.0949 | 0.600 |
| 0.45 | 0.0594 | 0.520 | 0.0680 | 0.560 |
| 0.50 | 0.0567 | 0.560 | 0.1330 | 0.640 |

By contrast, our cutoff-free Radical-Voronoi statistics separate `LS+SWAP+TDOF` from `LS`, `LS-match-phi`, `LS-match-Z`, and `LS+SWAP`, and survive linear partial-OLS regression on $(\phi, \langle Z \rangle)$ across all 25 packings per $\Delta$ (reporting unexplained variance $1 - R^2$, residual AUC, and Cohen's $d$):

| $\Delta$ | Metric | `LS` vs `TDOF` (AUC, $d$) | `Match-phi` (AUC, $d$) | `Match-Z` (AUC, $d$) | `SWAP` vs `TDOF` (AUC, $d$) | Partial-OLS$\mid(\phi,Z)$ ($1-R^2$, AUC, $d$) |
|---:|---|---:|---:|---:|---:|---:|
| 0.25 | $g(r)$ peak-min | 1.000, +2.42 | 1.000, +2.57 | 1.000, +2.48 | 0.560, +0.29 | 0.427, 0.770, +0.99 |
| 0.25 | $\Psi_{\mathrm{iso}}$ (sphericity) | **1.000, +13.84** | **1.000, +17.51** | **1.000, +14.44** | 0.760, +0.73 | **0.136, 0.990, +3.36** |
| 0.25 | $\Psi_{\mathrm{ins}}$ (MC inscribed) | **1.000, -5.10** | **1.000, -1.52** | **1.000, -2.48** | **1.000, -2.67** | 0.202, 0.650, -0.39 |
| 0.25 | $\Psi_{\mathrm{het}}$ (RV vol-cov) | **1.000, -8.98** | 0.680, -0.75 | **1.000, -3.39** | **1.000, -2.96** | 0.177, 0.770, -0.92 |
| 0.25 | $\bar{g}_{\mathrm{RV}}$ (area-wtd gap) | **1.000, -19.51** | **1.000, -3.44** | **1.000, -7.72** | **1.000, -3.47** | 0.034, 0.950, -2.06 |
| 0.35 | $g(r)$ peak-min | 0.760, +0.62 | 0.720, +0.41 | 0.680, +0.77 | 0.560, -0.29 | 0.884, 0.590, +0.24 |
| 0.35 | $\Psi_{\mathrm{iso}}$ (sphericity) | **1.000, +7.80** | **1.000, +5.84** | **1.000, +6.58** | 0.720, +0.52 | **0.306, 1.000, +3.68** |
| 0.35 | $\Psi_{\mathrm{ins}}$ (MC inscribed) | **1.000, -6.53** | **1.000, -3.67** | **1.000, -7.60** | **1.000, -3.73** | 0.161, 0.880, -1.56 |
| 0.35 | $\Psi_{\mathrm{4gap}}$ (mean 4th-gap) | **1.000, -7.77** | **1.000, -4.15** | **1.000, -10.08** | **1.000, -3.88** | 0.158, 0.950, -2.09 |
| 0.35 | $\Psi_{\mathrm{het}}$ (RV vol-cov) | **1.000, -11.64** | 0.960, -1.63 | **1.000, -4.20** | **1.000, -3.96** | 0.201, 0.870, -1.50 |
| 0.45 | $g(r)$ peak-min | 0.760, +0.97 | 0.760, +0.97 | 0.680, +0.97 | 0.720, +0.49 | 0.985, 0.770, +0.83 |
| 0.45 | $\Psi_{\mathrm{iso}}$ (sphericity) | **1.000, +9.24** | **1.000, +8.49** | **1.000, +11.08** | **1.000, +3.28** | **0.871, 1.000, +5.45** |
| 0.45 | $\Psi_{\mathrm{ins}}$ (MC inscribed) | **1.000, -5.46** | **1.000, -23.13** | **1.000, -4.34** | **1.000, -5.82** | **0.298, 1.000, -3.46** |
| 0.45 | $\Psi_{\mathrm{het}}$ (RV vol-cov) | **1.000, -9.53** | **1.000, -8.77** | **1.000, -5.53** | **1.000, -8.10** | **0.382, 1.000, -4.23** |
| 0.45 | $\Psi_\eta = \mathrm{Std}(\eta)$ | **1.000, -6.58** | **1.000, -5.98** | **1.000, -3.86** | **1.000, -5.01** | **0.476, 1.000, -3.40** |
| 0.50 | $g(r)$ peak-min | 0.800, +1.05 | 0.640, +0.58 | 0.680, +0.59 | 0.560, +0.44 | 0.929, 0.680, +0.77 |
| 0.50 | $\Psi_{\mathrm{iso}}$ (sphericity) | **1.000, +9.40** | **1.000, +9.67** | **1.000, +7.20** | **1.000, +3.69** | **0.983, 1.000, +4.29** |
| 0.50 | $\Psi_{\mathrm{ins}}$ (MC inscribed) | **1.000, -9.39** | **1.000, -10.18** | **1.000, -4.67** | **1.000, -5.36** | **0.369, 1.000, -3.64** |
| 0.50 | $\Psi_{\mathrm{het}}$ (RV vol-cov) | **1.000, -7.73** | **1.000, -5.43** | **1.000, -3.09** | **1.000, -6.12** | **0.486, 1.000, -3.25** |
| 0.50 | $\Psi_\eta = \mathrm{Std}(\eta)$ | **1.000, -6.93** | **1.000, -4.76** | **1.000, -3.32** | **1.000, -7.42** | **0.662, 1.000, -3.44** |
| 0.50 | $\Psi_{\mathrm{4gap}}$ (mean 4th-gap) | **1.000, -11.19** | **1.000, -7.13** | **1.000, -3.83** | **1.000, -5.89** | **0.235, 1.000, -3.64** |

**What These Statistics Capture Strictly Beyond $(\phi, \langle Z \rangle)$:**
1. **Isoperimetric cell regularity ($\Psi_{\mathrm{iso}}$):** Uniform compression of plain `LS` barely changes cell shape (`LS`, `LS-match-phi`, and `LS-match-Z` agree to $\le 0.0013$ at every $\Delta$), explaining why $87.1\%$ ($\Delta = 0.45$) and $98.3\%$ ($\Delta = 0.50$) of the variance in $\Psi_{\mathrm{iso}}$ is **strictly orthogonal to $(\phi, \langle Z \rangle)$** while separating `LS+SWAP+TDOF` with **AUC $= 1.000$** ($d = +4.29$ to $+5.45$). Note that $\Psi_{\mathrm{iso}}$ rises sharply already in `LS+SWAP` (packing more isotropic, less stretched polyhedra via diameter-swap annealing) and increases further with TDOF at $\Delta \ge 0.45$.
2. **Multi-scale Apollonian cage closure ($\Psi_{\mathrm{ins}}, \Psi_{\mathrm{het}}, \Psi_\eta, \Psi_{\mathrm{4gap}}$):** Whereas `LS+SWAP` improves cell sphericity without closing small-sphere interstitial pores, TDOF collapses $\Psi_{\mathrm{ins}}$ by **two orders of magnitude** (`0.0107 -> 0.0001` at $\Delta = 0.50$) and cuts $\Psi_{\mathrm{het}}$ by $23\%$ (`0.5021 -> 0.3876`), achieving **AUC $= 1.000$** across all 16 pairwise contrasts (`LS`, `LS-match-phi`, `LS-match-Z`, and `LS+SWAP` vs. `LS+SWAP+TDOF`) for $\Psi_{\mathrm{ins}}$ and $\Psi_{\mathrm{4gap}}$, and **AUC $= 1.000$** in partial-OLS residuals orthogonal to $(\phi, \langle Z \rangle)$ at high dispersity ($\Delta = 0.45, 0.50$) with $30\%\text{--}66\%$ unexplained variance!
3. **Negative control — steric solid-angle coverage $\kappa$:** By contrast, purely mean-coordination-proxy statistics such as $\kappa$ have $1 - R^2 = 0.000\text{--}0.001$ after regressing out $(\phi, \langle Z \rangle)$ (residual AUC $= 0.55\text{--}0.79$), proving that our partial-OLS protocol sharply distinguishes genuine higher-order geometric structure from disguised functions of $(\phi, \langle Z \rangle)$.

### 3.4 Suite 4 (Question 2A): Exact Affine–Nonaffine Elastic Moduli & Four-Factor Decomposition

#### Table 4A. Hertzian Elastic Moduli, Nonaffinity, and Particle-Level Mobility Correlations ($\Delta\phi = 10^{-3}$, $N = 256$)

| $\Delta$ | Protocol | $Z_{\mathrm{all}}$ | $Z_{\mathrm{bb}}$ | $N_{\mathrm{SS}}$ | $K_{\mathrm{aff}}$ | $K_{\mathrm{na}}$ | $K$ | $\chi_K$ | $G_{\mathrm{aff}}$ | $G_{\mathrm{na}}$ | $G$ | $\chi_G$ | $G/K$ | $v_{\mathrm{na}}^{\mathrm{rms}}$ | $\mathrm{Corr}(\ln v_{\mathrm{na}}^2, Z)$ | $\mathrm{Corr}(\ln v_{\mathrm{na}}^2, \sigma)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | `LS` | 5.64 | 6.18 | 24 | 0.0063 | 0.0011 | 0.0052 | 0.1806 | 0.0038 | 0.0037 | 0.0001 | 0.9656 | 0.0255 | 4.562 | -0.267 | -0.212 |
| 0.25 | `LS+SWAP` | 5.90 | 6.18 | 25 | 0.0067 | 0.0013 | 0.0054 | 0.1912 | 0.0040 | 0.0039 | 0.0001 | 0.9640 | 0.0267 | 5.986 | -0.278 | -0.231 |
| 0.25 | `LS+SWAP+TDOF` | 6.70 | 6.70 | 92 | 0.0082 | 0.0008 | 0.0074 | 0.1031 | 0.0050 | 0.0038 | 0.0011 | 0.7752 | **0.1509** | **1.456** | -0.312 | -0.262 |
| 0.25 | `LS-match-Z` | 6.75 | 6.94 | 120 | 0.0293 | 0.0045 | 0.0248 | 0.1536 | 0.0171 | 0.0145 | 0.0026 | 0.8500 | 0.1037 | 1.968 | -0.273 | -0.210 |
| 0.35 | `LS` | 5.30 | 6.16 | 21 | 0.0067 | 0.0014 | 0.0054 | 0.2057 | 0.0041 | 0.0040 | 0.0002 | 0.9567 | 0.0335 | 3.161 | -0.288 | -0.242 |
| 0.35 | `LS+SWAP` | 5.34 | 6.20 | 25 | 0.0078 | 0.0018 | 0.0060 | 0.2312 | 0.0047 | 0.0046 | 0.0001 | 0.9756 | 0.0191 | 7.080 | -0.308 | -0.271 |
| 0.35 | `LS+SWAP+TDOF` | 6.70 | 6.73 | 96 | 0.0092 | 0.0011 | 0.0082 | 0.1149 | 0.0055 | 0.0043 | 0.0012 | 0.7773 | **0.1507** | **2.012** | -0.319 | -0.262 |
| 0.35 | `LS-match-Z` | 6.72 | 7.05 | 131 | 0.0376 | 0.0059 | 0.0317 | 0.1563 | 0.0221 | 0.0186 | 0.0036 | 0.8391 | 0.1118 | 3.286 | -0.228 | -0.149 |
| 0.45 | `LS` | 4.60 | 6.15 | 18 | 0.0080 | 0.0017 | 0.0063 | 0.2170 | 0.0048 | 0.0046 | 0.0002 | 0.9632 | 0.0286 | 4.494 | -0.240 | -0.185 |
| 0.45 | `LS+SWAP` | 4.78 | 6.25 | 27 | 0.0108 | 0.0024 | 0.0084 | 0.2235 | 0.0064 | 0.0060 | 0.0004 | 0.9402 | 0.0463 | 4.613 | -0.283 | -0.268 |
| 0.45 | `LS+SWAP+TDOF` | 6.40 | 6.57 | 74 | 0.0103 | 0.0015 | 0.0088 | 0.1449 | 0.0061 | 0.0049 | 0.0012 | 0.8039 | **0.1367** | **2.855** | -0.310 | -0.287 |
| 0.45 | `LS-match-Z` | 6.58 | 7.11 | 134 | 0.0492 | 0.0069 | 0.0423 | 0.1400 | 0.0287 | 0.0238 | 0.0049 | 0.8301 | 0.1152 | 3.079 | -0.186 | -0.142 |
| 0.50 | `LS` | 4.51 | 6.24 | 25 | 0.0110 | 0.0024 | 0.0086 | 0.2198 | 0.0065 | 0.0061 | 0.0003 | 0.9517 | 0.0364 | 5.857 | -0.243 | -0.226 |
| 0.50 | `LS+SWAP` | 4.17 | 6.24 | 24 | 0.0110 | 0.0024 | 0.0086 | 0.2246 | 0.0067 | 0.0064 | 0.0003 | 0.9589 | 0.0319 | 7.435 | -0.279 | -0.245 |
| 0.50 | `LS+SWAP+TDOF` | 6.41 | 6.64 | 82 | 0.0115 | 0.0017 | 0.0099 | 0.1442 | 0.0070 | 0.0054 | 0.0016 | 0.7708 | **0.1620** | **2.635** | -0.281 | -0.238 |
| 0.50 | `LS-match-Z` | 6.49 | 7.23 | 144 | 0.0582 | 0.0089 | 0.0493 | 0.1520 | 0.0329 | 0.0268 | 0.0061 | 0.8169 | 0.1224 | 3.142 | -0.242 | -0.209 |

#### Table 4B. Exact Four-Factor Log-Decomposition $\ln(M_{\mathrm{TDOF}}/M_{\mathrm{LS}}) = \Delta\ln\rho + \Delta\ln Z_{\mathrm{act}} + \Delta\ln\bar{w}_M + \Delta\ln(1-\chi_M)$ (Hertzian $\Delta\phi = 10^{-3}$)

| $\Delta$ | Modulus | Ratio $M_{\mathrm{TDOF}}/M_{\mathrm{LS}}$ | Total $\Delta\ln M$ | $\Delta\ln\rho$ | $\Delta\ln Z_{\mathrm{act}}$ | $\Delta\ln\bar{w}_M$ ($P(Z,\sigma)$) | $\Delta\ln(1-\chi_M)$ (NA) | Identity Error |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | $K$ | $1.43\times$ | +0.359 | +0.062 | +0.173 | +0.034 | +0.091 | `1.7e-16` |
| 0.25 | $G$ | **$13.04\times$** | +2.568 | +0.062 | +0.173 | +0.027 | **+2.307 (89.8%)** | `2.6e-14` |
| 0.35 | $K$ | $1.53\times$ | +0.424 | +0.062 | +0.235 | +0.020 | +0.108 | `5.0e-16` |
| 0.35 | $G$ | **$7.34\times$** | +1.994 | +0.062 | +0.235 | -0.005 | **+1.703 (85.4%)** | `5.1e-15` |
| 0.45 | $K$ | $1.42\times$ | +0.349 | +0.075 | +0.334 | **-0.148** | +0.088 | `3.3e-16` |
| 0.45 | $G$ | **$7.85\times$** | +2.060 | +0.075 | +0.334 | **-0.152** | **+1.803 (87.5%)** | `5.3e-15` |
| 0.50 | $K$ | $1.18\times$ | +0.167 | +0.083 | +0.354 | **-0.363** | +0.092 | `2.1e-15` |
| 0.50 | $G$ | **$5.35\times$** | +1.678 | +0.083 | +0.354 | **-0.335** | **+1.575 (93.9%)** | `4.4e-16` |

#### Table 4C. Size-Coordination Partition of Born Stiffness ($K_{\mathrm{aff}}, G_{\mathrm{aff}}$) and Bond Redundancy (Hertzian $\Delta\phi = 10^{-3}$)

| $\Delta$ | Protocol | $K_{SS}$ | $K_{LS}$ | $K_{LL}$ | $K_{Z\in[4,6]}$ | $K_{Z\in[7,12]}$ | $K_{Z>12}$ | $\mathrm{Cov}(Z_i, w_i/Z_i)/K_{\mathrm{aff}}$ | $G_{Z>12}$ | $\langle r_e \rangle$ | Redundancy IPR |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | `LS` | 0.049 | 0.386 | 0.565 | 0.424 | 0.535 | 0.041 | +0.0857 | 0.042 | 0.0336 | 1.517 |
| 0.25 | `LS+SWAP+TDOF` | 0.057 | 0.391 | 0.552 | 0.340 | 0.526 | 0.134 | +0.0923 | 0.134 | 0.1070 | 1.466 |
| 0.35 | `LS` | 0.026 | 0.284 | 0.689 | 0.348 | 0.436 | 0.216 | +0.1637 | 0.214 | 0.0310 | 1.945 |
| 0.35 | `LS+SWAP+TDOF` | 0.026 | 0.346 | 0.628 | 0.307 | 0.360 | 0.332 | +0.1714 | 0.335 | 0.1114 | 1.787 |
| 0.45 | `LS` | 0.007 | 0.205 | 0.788 | 0.336 | 0.312 | 0.353 | +0.2272 | 0.353 | 0.0299 | 2.337 |
| 0.45 | `LS+SWAP+TDOF` | 0.013 | 0.288 | 0.699 | 0.296 | 0.221 | 0.483 | +0.2586 | 0.481 | 0.0895 | 2.583 |
| 0.50 | `LS` | 0.006 | 0.194 | 0.800 | 0.293 | 0.288 | 0.419 | +0.2560 | 0.422 | 0.0434 | 2.281 |
| 0.50 | `LS+SWAP+TDOF` | 0.011 | 0.274 | 0.715 | 0.275 | 0.206 | **0.519** | **+0.2937** | **0.525** | 0.0997 | 2.779 |

#### Table 4D. Harmonic Contact-Law Cross-Check ($\Delta\phi = 10^{-3}$) & Overcompression / Matched-Pressure Scaling

| $\Delta$ | Protocol | $Z_{\mathrm{bb}}$ | $K_{\mathrm{harm}}$ | $\chi_K$ | $G_{\mathrm{harm}}$ | $\chi_G$ | $G/K$ | $G_{\mathrm{TDOF}}/G_{\mathrm{LS}}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | `LS` | 6.18 | 0.1801 | 0.4560 | 0.0050 | 0.9751 | 0.0279 | 1.00$\times$ |
| 0.25 | `LS+SWAP+TDOF` | 6.65 | 0.2896 | 0.2954 | 0.0440 | 0.8228 | **0.1514** | **8.80$\times$** |
| 0.35 | `LS` | 6.19 | 0.1258 | 0.5252 | 0.0079 | 0.9515 | 0.0631 | 1.00$\times$ |
| 0.35 | `LS+SWAP+TDOF` | 6.67 | 0.2208 | 0.3749 | 0.0358 | 0.8299 | **0.1614** | **4.53$\times$** |
| 0.45 | `LS` | 6.17 | 0.0732 | 0.6166 | 0.0040 | 0.9658 | 0.0539 | 1.00$\times$ |
| 0.45 | `LS+SWAP+TDOF` | 6.51 | 0.1415 | 0.4869 | 0.0202 | 0.8793 | **0.1413** | **5.06$\times$** |
| 0.50 | `LS` | 6.21 | 0.0573 | 0.6429 | 0.0036 | 0.9618 | 0.0619 | 1.00$\times$ |
| 0.50 | `LS+SWAP+TDOF` | 6.56 | 0.1294 | 0.4814 | 0.0184 | 0.8772 | **0.1415** | **5.13$\times$** |

- **Overcompression scaling ($\Delta\phi \in \{3\times 10^{-4}, 10^{-3}, 3\times 10^{-3}, 10^{-2}\}$):** In `LS+SWAP+TDOF`, $G/K$ remains strictly finite right down to $\Delta\phi = 3\times 10^{-4}$ for both Hertzian (`G/K = 0.120` at $\Delta=0.35$, `0.130` at $\Delta=0.50$) and Harmonic (`0.144` and `0.139`, with $G_{\mathrm{harm}} = 0.0296$ and $0.0172$ staying finite!), whereas plain `LS` collapses toward zero ($G/K = 0.024\text{--}0.048$ Harmonic; $G/K = 0.025$ Hertzian at $\Delta=0.50$).
- **Matched Hertzian pressure ($P = 10^{-5}$):** At $\Delta = 0.35$, $G_{\mathrm{TDOF}} = 1.35\times 10^{-3}$ vs. $G_{\mathrm{LS}} = 1.9\times 10^{-4}$ ($7.1\times$, $G/K = 0.153$ vs. $0.030$); at $\Delta = 0.50$, $G_{\mathrm{TDOF}} = 1.48\times 10^{-3}$ vs. $G_{\mathrm{LS}} = 3.0\times 10^{-5}$ ($49\times$, $G/K = 0.150$ vs. $0.006$).
- **Beyond mean $\langle Z \rangle$ (`LS-match-Z` comparison in Table 4A):** Although `LS-match-Z` is compressed to *higher* backbone coordination ($Z_{\mathrm{bb}} = 6.94\text{--}7.23$) and *more* self-stress states ($N_{\mathrm{SS}} = 120\text{--}144$) than `LS+SWAP+TDOF` ($Z_{\mathrm{bb}} = 6.57\text{--}6.73$, $N_{\mathrm{SS}} = 74\text{--}96$), `LS+SWAP+TDOF` STILL achieves strictly higher $G/K$ (`0.137–0.162` vs. `0.104–0.122`), strictly lower shear nonaffinity $\chi_G$ (`0.771–0.804` vs. `0.817–0.850`), and strictly smaller nonaffine velocity $v_{\mathrm{na}}^{\mathrm{rms}}$ at every single $\Delta$. Thus the Apollonian multi-scale contact geometry captured by Theorem 2 suppresses shear nonaffinity **strictly more efficiently per excess contact** than isotropic overcompression.

### 3.5 Suite 5 (Question 2B): Departure from Linear Response Under AQS Simple Shear & Isotropic Compression ($N = 256$)

#### Table 5A. AQS Simple Shear — Hertzian ($\Delta\phi = 10^{-3}$) & Harmonic ($\Delta\phi = 10^{-3}$)

| Potential | $\Delta$ | Protocol | $\gamma_{\mathrm{brk}}^{\mathrm{lin}}$ | $\gamma_{\mathrm{cc}}$ | $\gamma_{\mathrm{nl},10}$ | $\gamma_y$ | $\sigma_y$ | $N_{\mathrm{brk}}@\mathrm{nl10}$ | $D_{\mathrm{na}}(10^{-3})$ | $\mathcal{D}(10^{-3})$ | $\mathcal{D}(5\times 10^{-3})$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hertz | 0.25 | `LS` | 7.67e-5 | 1.00e-5 | 1.20e-4 | 4.25e-3 | 6.62e-7 | 4.00 | 3.89e-3 | -0.464 | -0.650 |
| Hertz | 0.25 | `LS+SWAP+TDOF` | 5.96e-5 | 5.00e-5 | **1.17e-3** | **3.00e-2** | **4.11e-5** | **33.67** | **1.45e-3** | -0.161 | -0.439 |
| Hertz | 0.35 | `LS` | 7.72e-5 | 1.00e-5 | 1.00e-5 | 2.20e-3 | 3.05e-7 | 2.00 | 4.74e-3 | -0.648 | -0.972 |
| Hertz | 0.35 | `LS+SWAP+TDOF` | 7.28e-5 | 5.33e-5 | **1.27e-3** | **3.00e-2** | **3.26e-5** | **38.00** | **2.36e-3** | -0.104 | -0.370 |
| Hertz | 0.45 | `LS` | 2.23e-4 | 1.80e-4 | 5.35e-4 | 2.50e-3 | 9.21e-7 | 7.00 | 3.34e-3 | +1.196 | -0.331 |
| Hertz | 0.45 | `LS+SWAP+TDOF` | 2.52e-4 | 1.03e-4 | **1.87e-3** | **3.00e-2** | **3.32e-5** | **48.33** | **2.44e-3** | -0.053 | -0.281 |
| Hertz | 0.50 | `LS` | 1.81e-4 | 4.00e-5 | 1.13e-4 | 1.49e-3 | 2.49e-6 | 1.67 | 3.57e-3 | +0.137 | -0.422 |
| Hertz | 0.50 | `LS+SWAP+TDOF` | 6.51e-5 | 3.33e-5 | **1.18e-3** | **3.00e-2** | **5.32e-5** | **34.67** | **2.80e-3** | +0.007 | -0.206 |
| Harm | 0.25 | `LS` | 8.29e-5 | 1.50e-5 | 2.50e-5 | 1.40e-3 | 2.16e-5 | 1.00 | 4.98e-3 | +0.139 | -0.859 |
| Harm | 0.25 | `LS+SWAP+TDOF` | 4.18e-6 | 1.00e-5 | **1.25e-3** | **3.00e-2** | **8.62e-4** | **37.00** | **1.46e-3** | -0.103 | -0.473 |
| Harm | 0.35 | `LS` | 1.83e-4 | 7.00e-5 | 2.00e-4 | 3.50e-3 | 2.06e-5 | 1.00 | 1.73e-2 | +2.813 | +0.126 |
| Harm | 0.35 | `LS+SWAP+TDOF` | 3.06e-5 | 4.00e-5 | **3.50e-4** | **3.00e-2** | **4.55e-4** | **9.50** | **2.70e-3** | -0.200 | -0.457 |
| Harm | 0.45 | `LS` | 1.12e-5 | 1.00e-5 | 3.05e-4 | 3.35e-4 | 1.08e-5 | 9.00 | 7.14e-3 | -0.180 | -0.700 |
| Harm | 0.45 | `LS+SWAP+TDOF` | 1.45e-4 | 4.00e-5 | **1.60e-3** | **3.00e-2** | **3.01e-4** | **62.00** | **2.29e-3** | -0.084 | -0.408 |
| Harm | 0.50 | `LS` | 7.16e-5 | 4.00e-5 | 1.52e-2 | 2.53e-3 | 2.26e-5 | 89.50 | 5.67e-3 | -0.064 | -0.333 |
| Harm | 0.50 | `LS+SWAP+TDOF` | 6.46e-5 | 1.05e-4 | 4.75e-4 | **3.00e-2** | **2.76e-4** | 11.50 | **2.62e-3** | -0.179 | -0.470 |

#### Table 5B. AQS Isotropic Compression — Hertzian ($\Delta\phi = 10^{-3}$) & Harmonic ($\Delta\phi = 10^{-3}$)

| Potential | $\Delta$ | Protocol | $\varepsilon_{\mathrm{cc}}$ | $\varepsilon_{\mathrm{nl},10}$ | $\mathcal{D}(10^{-3})$ | $\mathcal{D}(5\times 10^{-3})$ | $D_{\mathrm{na}}(10^{-3})$ | $\Delta Z(5\times 10^{-3})$ | $N_{\mathrm{made}}(5\times 10^{-3})$ | $N_{\mathrm{brk}}(5\times 10^{-3})$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Hertz | 0.25 | `LS` | 1.00e-5 | 1.00e-3 | +0.149 | +0.572 | 2.19e-3 | +0.305 | 65.5 | 26.5 |
| Hertz | 0.25 | `LS+SWAP+TDOF` | 1.03e-4 | 8.67e-4 | +0.159 | +0.661 | **6.83e-4** | +0.268 | 39.0 | **4.7** |
| Hertz | 0.35 | `LS` | 1.00e-5 | 6.00e-4 | +0.168 | +0.622 | 2.51e-3 | +0.297 | 50.0 | 12.0 |
| Hertz | 0.35 | `LS+SWAP+TDOF` | 4.33e-5 | 7.33e-4 | +0.163 | +0.672 | **9.27e-4** | +0.294 | 40.7 | **3.0** |
| Hertz | 0.45 | `LS` | 8.00e-5 | 1.00e-3 | +0.121 | +0.343 | 6.43e-3 | +0.645 | 155.5 | 73.0 |
| Hertz | 0.45 | `LS+SWAP+TDOF` | 1.33e-4 | 6.00e-4 | +0.169 | +0.698 | **1.66e-3** | +0.398 | 56.0 | **5.0** |
| Hertz | 0.50 | `LS` | 3.67e-5 | 3.17e-3 | +0.104 | +0.436 | 5.09e-3 | +0.531 | 107.3 | 39.3 |
| Hertz | 0.50 | `LS+SWAP+TDOF` | 2.33e-5 | 7.33e-4 | +0.163 | +0.651 | **1.99e-3** | +0.453 | 69.0 | **11.0** |
| Harm | 0.25 | `LS` | 2.00e-5 | 1.00e-2 | -0.034 | +0.012 | 7.48e-3 | +0.262 | 80.0 | 46.5 |
| Harm | 0.25 | `LS+SWAP+TDOF` | 4.00e-5 | **1.00e-2** | +0.009 | +0.040 | **1.10e-3** | +0.281 | 42.0 | **6.0** |
| Harm | 0.35 | `LS` | 3.00e-5 | 2.50e-3 | -0.002 | -0.778 | 6.10e-3 | +0.453 | 199.0 | 141.0 |
| Harm | 0.35 | `LS+SWAP+TDOF` | 5.00e-5 | **8.75e-3** | +0.010 | +0.061 | **1.63e-3** | +0.254 | 47.0 | **14.5** |
| Harm | 0.45 | `LS` | 2.00e-5 | 1.33e-3 | -0.429 | -0.096 | 3.39e-2 | +0.359 | 100.0 | 54.0 |
| Harm | 0.45 | `LS+SWAP+TDOF` | 3.00e-5 | **6.75e-3** | +0.015 | +0.080 | **2.51e-3** | +0.238 | 54.0 | **23.5** |
| Harm | 0.50 | `LS` | 1.00e-5 | 2.50e-3 | -0.036 | +0.081 | 9.03e-3 | +0.336 | 78.0 | 35.0 |
| Harm | 0.50 | `LS+SWAP+TDOF` | 5.00e-5 | **8.75e-3** | +0.016 | +0.065 | **3.41e-3** | +0.434 | 80.0 | **24.5** |

**Key Nonlinear Mechanics Takeaways:**
1. **Simple shear (softening & self-stress buffering):** Under Hertzian shear, `LS+SWAP+TDOF` buffers **$33.7\text{--}48.3$ broken contacts** before $10\%$ departure from linearity ($\gamma_{\mathrm{nl},10} = 1.17\text{--}1.87\times 10^{-3}$), whereas isostatic `LS` departs after only $1.7\text{--}7.0$ broken contacts ($\gamma_{\mathrm{nl},10} = 1.0\times 10^{-5}\text{--}5.4\times 10^{-4}$). Nonaffine motion $D_{\mathrm{na}}(10^{-3})$ drops by $21\%\text{--}63\%$, yielding is postponed past $\gamma = 3.0\times 10^{-2}$ (vs. $1.5\text{--}4.3\times 10^{-3}$ in `LS`), and yield stress $\sigma_y$ increases by **$21\times\text{--}107\times$** (Hertzian) and **$12\times\text{--}40\times$** (Harmonic). Even `LS+SWAP` alone remains brittle under shear ($\gamma_y = 8\times 10^{-5}\text{--}10^{-2}$, large $D_{\mathrm{na}}$ up to $7.3\times 10^{-3}$).
2. **Isotropic compression (opposite-sign stiffening & Hertzian vs. Harmonic separation):** Under Hertzian compression, `LS+SWAP+TDOF` adheres closely to the analytic affine Hertzian stiffening prediction $\mathcal{D}_{\mathrm{comp}}^{\mathrm{Hertz,aff}}(10^{-3}) \approx +\frac{1}{4}\phi_0(10^{-3})/\Delta\phi_0 \approx +0.175$ (measured $+0.159\text{ to }+0.169$) with $2.6\times\text{--}3.9\times$ smaller $D_{\mathrm{na}}$ and $3.6\times\text{--}14.6\times$ fewer broken contacts than `LS`. Switching to the Harmonic law eliminates intrinsic bond curvature and exposes the pure structural contrast: `LS+SWAP+TDOF` stays smooth and linearly elastic up to $\varepsilon_{\mathrm{nl},10} = 6.75\text{--}10.0\times 10^{-3}$ (mild stiffening $+0.04\text{--}0.08$ at $\varepsilon_V = 5\times 10^{-3}$), whereas plain `LS` suffers abrupt nonaffine buckling softenings ($\mathcal{D} = -0.429$ at $\Delta = 0.45$, $-0.778$ at $\Delta = 0.35$) with up to $13.5\times$ larger $D_{\mathrm{na}}$ and $9.7\times$ more broken contacts.

### 3.6 Suite 6: Finite-Size Scaling Cross-Check ($N = 512$ vs. $N = 256$)

| $\Delta$ | $N$ | Protocol | $\phi_J$ | $Z_{\mathrm{all}}$ | $Z_{\mathrm{bb}}$ | $f_{\mathrm{ratt}}$ | $\Psi_{\mathrm{het}}$ | $\Psi_\eta$ | $\beta_{\eta\sigma}$ | $\Psi_{\mathrm{ins}}$ | $K_{\mathrm{hertz}}$ | $G_{\mathrm{hertz}}$ | $\chi_K$ | $\chi_G$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.35 | 256 | `LS` | 0.6737 | 5.46 | 6.14 | 0.1508 | 0.2331 | 0.0717 | 0.2115 | 0.0037 | 0.0054 | 0.0002 | 0.2073 | 0.9560 |
| 0.35 | 256 | `LS+SWAP+TDOF` | 0.7084 | 6.73 | 6.74 | 0.0117 | 0.1959 | 0.0612 | 0.1869 | 0.0000 | 0.0082 | 0.0012 | 0.1149 | 0.7773 |
| 0.35 | 512 | `LS` | 0.6784 | 5.79 | 6.35 | 0.1152 | 0.2277 | 0.0700 | 0.2072 | 0.0025 | 0.0103 | 0.0006 | 0.1876 | 0.9195 |
| 0.35 | 512 | `LS+SWAP+TDOF` | 0.7078 | 6.70 | 6.71 | 0.0078 | 0.1778 | 0.0580 | 0.1840 | 0.0000 | 0.0091 | 0.0012 | 0.1302 | 0.8023 |
| 0.50 | 256 | `LS` | 0.7046 | 4.99 | 6.21 | 0.2773 | 0.5021 | 0.1000 | 0.2254 | 0.0107 | 0.0086 | 0.0003 | 0.2198 | 0.9517 |
| 0.50 | 256 | `LS+SWAP+TDOF` | 0.7296 | 6.53 | 6.64 | 0.0664 | 0.3876 | 0.0806 | 0.1938 | 0.0001 | 0.0099 | 0.0016 | 0.1442 | 0.7708 |
| 0.50 | 512 | `LS` | 0.7048 | 4.84 | 6.18 | 0.2832 | 0.5023 | 0.0991 | 0.2261 | 0.0121 | 0.0076 | 0.0002 | 0.2321 | 0.9637 |
| 0.50 | 512 | `LS+SWAP+TDOF` | 0.7268 | 6.46 | 6.64 | 0.0771 | 0.3571 | 0.0759 | 0.1899 | 0.0002 | 0.0095 | 0.0012 | 0.1447 | 0.8157 |

Doubling the system size to $N = 512$ confirms that the hyperstatic coordination plateau ($Z_{\mathrm{all}} \approx 6.46\text{--}6.70$, $Z_{\mathrm{bb}} \approx 6.64\text{--}6.71$), the Radical-Voronoi multi-scale caging separation ($\Psi_{\mathrm{het}}, \Psi_\eta, \beta_{\eta\sigma}, \Psi_{\mathrm{ins}}$ actually *sharpen* slightly at $N = 512$), and the order-of-magnitude shear modulus / nonaffinity contrast ($G/K$ and $\chi_G$) are genuine bulk structural phenomena rather than finite-size artifacts.

---

## 4. Scope, Limitations, and Finite-Size Verification

- **System sizes and finite-size scaling:** Primary 5-ensemble statistics are computed across $N = 256$ (5 independent seeds $\times$ 4 dispersities $\times$ 5 ensembles $= 100$ packings), cross-checked directly at $N = 512$ ($\Delta \in \{0.35, 0.50\}$, $8$ large packings) where all structural separation metrics ($\Psi_{\mathrm{het}}, \Psi_\eta, \beta_{\eta\sigma}, \Psi_{\mathrm{ins}}$) and elastic nonaffinity ratios ($\chi_K, \chi_G, G/K$) remain quantitatively consistent.
- **TDOF implementation fidelity:** To guarantee exact mechanical force balance ($\|\mathbf{F}\|_\infty < 10^{-11}$, exact 3 translational zero modes) at arbitrarily small overcompression $\Delta\phi \ge 3\times 10^{-4}$ without unjammed hard-sphere gap artifacts, Stage 1 `LS`/`LS+SWAP` growth is finished via fixed-radius soft-sphere bisection to $\phi_J$, while Stage 2 late TDOF combines Hoy's individual hard-sphere rattler growth ($\mathcal{G}_i/2$), restricted volume-conserving tethered TDOF minimization (Hagh et al. 2022), and exact inscribed-sphere rattler closing before **permanently freezing all radii** prior to fixed-radius jamming and all mechanical measurements.
- **Contact-law generality:** All elastic moduli and nonlinear AQS findings are verified under both Hertzian (Hoy 2025 Eq. 4) and Harmonic contact laws, confirming that hyperstatic nonaffine suppression and shear–compression asymmetry are structural consequences of the quenched contact network rather than artifacts of a specific potential exponent.

---

## 5. Verified References

Every reference below was directly opened and verified during this work:

1. R. S. Hoy, *Ultrastable jammed sphere packings with a wide range of particle dispersities*, Phys. Rev. E **112**, 045417 (2025), `https://arxiv.org/abs/2506.16521`.
2. V. F. Hagh, S. R. Nagel, A. J. Liu, M. L. Manning, and E. I. Corwin, *Transient learning degrees of freedom for introducing function in materials*, Proc. Natl. Acad. Sci. U.S.A. **119**, e2117622119 (2022), `https://arxiv.org/abs/2105.10846`.
3. C. Brito, E. Lerner, and M. Wyart, *Theory for swap acceleration near the glass and jamming transitions for continuously polydisperse particles*, Phys. Rev. X **8**, 031050 (2018), `https://arxiv.org/abs/1801.03796`.
4. P. K. Morse and E. I. Corwin, *Local stability of spheres via the convex hull and the radical Voronoi diagram*, Phys. Rev. E **108**, 064901 (2023), `https://arxiv.org/abs/2309.16484`.
5. C. E. Maloney and A. Lemaître, *Amorphous systems in athermal, quasistatic shear*, Phys. Rev. E **74**, 016118 (2006), `https://arxiv.org/abs/cond-mat/0510677`.
6. A. Zaccone and E. Scossa-Romano, *Approximate analytical description of the nonaffine response of amorphous solids*, Phys. Rev. B **83**, 184205 (2011), `https://arxiv.org/abs/1102.0162`.
7. C. S. O'Hern, L. E. Silbert, A. J. Liu, and S. R. Nagel, *Jamming at zero temperature and zero applied stress: The epitome of disorder*, Phys. Rev. E **68**, 011306 (2003), `https://arxiv.org/abs/cond-mat/0304421`.
8. M. Ozawa, L. Berthier, and D. Coslovich, *Exploring the jamming transition over a wide range of critical densities*, SciPost Phys. **3**, 027 (2017), `https://arxiv.org/abs/1705.10156`.

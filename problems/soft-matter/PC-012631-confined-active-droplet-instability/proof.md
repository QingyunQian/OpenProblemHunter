# Internal-Flow Onset Versus Shape-Instability Onset in Plate-Confined 3D Isotropic Active Liquid-Crystal Droplets (`PC-012631`)

**Author**: Qingyun Qian — The Hong Kong University of Science and Technology (Guangzhou)  
**Problem**: [PC-012631](https://openrsi.foundation/openrsi-physics/#commons/p/PC-012631)  
**Verification**: [verify_all.py](verify_all.py) · [verification_output.txt](verification_output.txt)

---

## Executive Summary

We solve the full three-dimensional (3D) linear stability problem for a quiescent, isotropic, shear-aligning extensile active liquid-crystal droplet of equilibrium footprint radius $R$ confined between two stationary parallel no-slip plates separated by gap $H$, immersed in a passive Newtonian fluid of matched viscosity $\eta$ and interfacial tension $\gamma$, **without invoking the thin-gap lubrication approximation**. Retaining orientational relaxation $\tau_{\mathrm{LC}}$, single-constant Frank elasticity $K\nabla^2\mathbf{Q}$ (equivalently correlation length $\ell = \sqrt{K/A_0} = \sqrt{D_Q\tau_{\mathrm{LC}}}$), flow alignment $\lambda$, extensile active stress $-(\eta/\tau_a)\mathbf{Q}$, full 3D normal/tangential dynamic stress balance with Laplace pressure, and kinematic interface advection, the six material parameters collapse to two dimensionless control groups:

$$\alpha \equiv \frac{\lambda \tau_{\mathrm{LC}}}{\tau_a} > 1 \quad (\text{bulk threshold } \alpha_{\mathrm{bulk}} = 1), \qquad \Gamma \equiv \frac{\gamma \tau_{\mathrm{LC}}}{\eta \ell} > 0,$$

with dimensionless droplet geometry $(\hat{R}, \hat{H}) = (R/\ell, H/\ell)$ and growth rate $\sigma = \omega\tau_{\mathrm{LC}}$.

Our main results resolve the paradox highlighted by Sessa *et al.* (*Phys. Rev. Research* **8**, 013120, 2026) — namely why thin-gap lubrication predicts concurrent flow and shape instability whereas experiments exhibit spontaneous internal circulation inside shape-stable droplets:

1. **Exact 3D Structural & Energy Theorems (Theorem 1)**:
   - Every 3D interior perturbation obeys the exact factored PDEs $(\nabla^2 + \kappa_\omega^2)\nabla^2\boldsymbol{\omega} = \mathbf{0}$ and $(\omega\tau_{\mathrm{LC}} + 1 - \ell^2\nabla^2)\nabla^2 p = 0$, where $\kappa_\omega = \sqrt{(\alpha - 1 - \omega\tau_{\mathrm{LC}})/\ell^2}$.
   - Every **shape-preserving** ($h \equiv 0$) 3D eigenmode has a **strictly real spectrum** ($\mathrm{Im}\,\omega \equiv 0$, no oscillatory/Hopf instability without interfacial deformation), obeys an exact Rayleigh-quotient variational principle, and satisfies the universal bound $\omega\tau_{\mathrm{LC}} < \alpha - 1$. The same bound $\omega\tau_{\mathrm{LC}} < \alpha - 1$ holds for every real unstable deformable-interface mode with positive capillary energy $\mathcal{E}_{\mathrm{cap}}[h] \ge 0$.
   - Every **oscillatory / Hopf** eigenmode ($\mathrm{Im}\,\omega \neq 0$) obeys exact **capillary–order equipartition**,
     $$4\lambda\,\mathcal{E}_{\mathrm{cap}}[h] = a\,\|\mathbf{Q}\|^2 \qquad \left(a = \frac{\eta}{\tau_a}\right),$$
     verified numerically to relative error $4.32 \times 10^{-16}$.
   - **Stationary-vs-Hopf Dichotomy for Shape Instability**: At any stationary ($\omega = 0$) neutral point of a shape-deforming mode ($m \ge 2$), the kinematic condition $\omega h = u_r|_{r=R}$ forces $u_r|_{r=R} = 0$, proving that the stationary shape neutral boundary $\mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}(R, H)$ coincides identically with the rigid-interface ($\gamma = \infty$) $m = 2$ neutral boundary and is **completely independent of $\gamma$**. By contrast, the $\gamma$-dependent active-capillary **Hopf** branch $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}(R, H; \gamma)$ crosses $\mathrm{Re}\,\omega = 0$ with $\mathrm{Im}\,\omega \neq 0$, requires $\alpha > 1 + \eta_{\mathrm{ext}}/\eta = 2$ (above both the bulk threshold $1$ and the matched-viscosity interfacial threshold $2$), and is suppressed below a minimum gap $H_{\mathrm{Hopf}}^{\min}(\alpha)$.

2. **Identification of the 3D Internal-Circulation Eigenmode (Theorem 2)**:
   - Across all plate-confined droplets ($R/H \gtrsim 0.33$ for both free-anchoring $\partial_z\mathbf{Q} = \mathbf{0}$ and Dirichlet $\mathbf{Q} = \mathbf{0}$ plate conditions, covering every physically squeezed non-wetting pancake/disk droplet $R \ge H/2$) — and across the **entire** $(R, H)$ plane whenever $1 < \alpha \le 2$ — the eigenmode responsible for spontaneous internal circulation in shape-stable droplets is the **3D $m = 0$ even-vertical-parity purely azimuthal swirl mode**,
     $$\mathbf{u}(r, \theta, z, t) = \bigl(0,\ u_\theta(r, z),\ 0\bigr) e^{\omega t}, \qquad p \equiv 0, \qquad h \equiv 0,$$
     exciting only $(Q_{r\theta}, Q_{\theta z})$ with zero radial velocity, zero normal stress, and zero interface deformation pointwise across $r = R$ for all $\gamma > 0$.
   - Its neutral curve $\mathcal{C}_{\mathrm{flow}}^{\mathrm{swirl}}(R, H)$ is $\gamma$-independent and admits exact closed-form asymptotes:
     - **Tall-cylinder limit ($H \gg R$)**: Torque-free exterior quiescence ($u_\theta^+ \equiv 0$, $u_\theta^-(R) = 0$) gives $Q_{r\theta}(r) = A J_2(\kappa_0 r)$ and
       $$R_{\mathrm{swirl}}^{\mathrm{2D}} = \frac{j'_{2,1}\,\ell}{\sqrt{\alpha - 1}} \approx \frac{3.0542369\,\ell}{\sqrt{\alpha - 1}} \quad (\partial_r\mathbf{Q}|_{r=R} = 0), \qquad \frac{j_{2,1}\,\ell}{\sqrt{\alpha - 1}} \approx \frac{5.1356223\,\ell}{\sqrt{\alpha - 1}} \quad (\mathbf{Q}|_{r=R} = 0).$$
     - **Wide-droplet limit ($R \gg H$)**:
       - Free-anchoring plates ($\partial_z\mathbf{Q}|_{z=\pm H/2} = \mathbf{0}$): exact Poiseuille-like vertical shear $u_\theta \propto \cos(\pi z/H)$, $Q_{\theta z} \propto \sin(\pi z/H)$ yields $H_{\mathrm{flow}}^{\mathrm{F}}(\infty) = \pi\ell/\sqrt{\alpha - 1}$.
       - Zero-order-parameter plates ($\mathbf{Q}|_{z=\pm H/2} = \mathbf{0}$): coupling between odd-$z$ $Q_{\theta z}$ (penalized at $k_z = 2\pi/H$) and even-$z$ $Q_{r\theta}$ (vanishing at $k_z = \pi/H$) triggers a **finite-wavenumber cellular/ring-vortex swirl instability** ($k_h^* H \approx 2.66$ at $H = 5\ell$) with slab threshold strictly below the 1D $2\pi$ bound ($\kappa_0 H = 5.6754 < 2\pi = 6.2832$), together with an edge-enhanced non-monotonic dip around $R/H \approx 1.5$ ($\alpha_c = 2.7073$ at $R = 6\ell$ vs $2.8591$ at $R = 32\ell$ for $H = 4\ell$).
   - **Extreme tall-column crossover ($R/H \lesssim 0.25$, $\alpha > 2$)**: In slender columns approaching the passive Rayleigh–Plateau cylinder limit ($H = \pi R$ free / $2\pi R$ pinned), an axisymmetric $m = 0$ odd-horizontal poloidal fountain roll briefly wins around $R/H \approx 0.20$, and for $R/H \lesssim 0.12$ an exact **$m = 1$ odd-horizontal axial dipolar shear roll** ($u_z^- = \dot{\gamma} r\cos\theta$, $u_z^+ = \dot{\gamma}(R^2/r)\cos\theta$, $Q_{xz} = \text{const}$ as $H \to \infty$) overtakes swirl because its $H \to \infty$ threshold $\alpha_c = 1 + \eta_{\mathrm{ext}}/\eta = 2$ carries zero Frank elastic cost and is independent of $R$.

3. **Exact Neutral Curves and Region $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}} \subset (R, H)$ (Theorem 3)**:
   - **Regime I ($1 < \alpha \le 2$, any $\Gamma > 0$)**: The active-capillary Hopf branch never destabilizes; $\mathcal{C}_{\mathrm{shape}} = \mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}$ is purely stationary and $\gamma$-independent, and lies strictly outside $\mathcal{C}_{\mathrm{flow}} = \mathcal{C}_{\mathrm{flow}}^{\mathrm{swirl}}$ everywhere in $(R, H)$ (by a factor $1.56\times\text{–}2.23\times$ in $R$). Thus $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}}$ is an unbounded band spanning the entire $(R, H)$ plane between $\mathcal{C}_{\mathrm{flow}}$ and $\mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}$.
   - **Regime II ($\alpha > 2$)**: $\mathcal{C}_{\mathrm{shape}}$ is the lower envelope of $\mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}$ and $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}(\Gamma)$:
     - For **moderate/high surface tension** ($\Gamma > \Gamma_{\mathrm{cross}}(\alpha)$, e.g. $\Gamma \gtrsim 1.1$ at $\alpha = 2.5$): $\mathcal{C}_{\mathrm{flow}} < \mathcal{C}_{\mathrm{shape}}$ across the entire plate-confined $(R, H)$ plane, yielding an unbounded band $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}}$.
     - For **low surface tension** ($\Gamma < \Gamma_{\mathrm{cross}}(\alpha)$, e.g. $\Gamma = 0.2, 0.5$ at $\alpha = 2.5$ or $\Gamma = 0.5$ at $\alpha = 3.5$): $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}$ crosses $\mathcal{C}_{\mathrm{flow}}^{\mathrm{swirl}}$ at a sharp codimension-2 transition height $H_\times(\alpha, \Gamma)$ (e.g. $H_\times \approx 9\text{–}10\ell$ for $\alpha = 2.5, \Gamma = 0.2$ and $H_\times \approx 14\ell$ for $\alpha = 2.5, \Gamma = 0.5$ with free plates). Internal swirl strictly precedes shape instability throughout the **confined low-$H$ band** $H_{\mathrm{flow}}(R) < H < H_\times$ (and $R_{\mathrm{flow}}(H) < R < R_{\mathrm{shape}}(H)$), whereas for $H > H_\times$ and $R_{\mathrm{shape}}^{\mathrm{Hopf}}(H) < R < R_{\mathrm{flow}}(H)$ oscillatory $m = 2$ interfacial waves set in before swirl.
   - Thin-gap lubrication (Sessa *et al.* 2026) omits both Frank elasticity and rotational/solenoidal in-plane flows ($\nabla_\perp \times \mathbf{u}_h = 0$), thereby annihilating the $m = 0$ swirl mode identically and collapsing internal flow onto potential normal-stress-driven interfacial motion.

---

## 1. Exact 3D Linearized Active Nematohydrodynamics Formulation

### 1.1 Governing Equations and Parameter Mapping

Following Sessa *et al.* (*Phys. Rev. Research* **8**, 013120, 2026, Eqs. (A1)–(A9)) and Varghese *et al.* (*Phys. Rev. Lett.* **125**, 268003, 2020), consider a 3D cylindrical active droplet occupying $\Omega_- = \{(r, \theta, z) : 0 \le r < R,\ |z| < H/2\}$ immersed in a passive Newtonian exterior fluid occupying $\Omega_+ = \{(r, \theta, z) : r > R,\ |z| < H/2\}$ between stationary parallel plates at $z = \pm H/2$. Linearizing the incompressible 3D active Beris–Edwards / Stokes equations around the quiescent isotropic base state $(\mathbf{u} = \mathbf{0},\ \mathbf{Q} = \mathbf{0},\ h = 0)$ — noting that passive Ericksen stresses are $\mathcal{O}(\mathbf{Q}^2)$ and vanish identically at linear order — yields:

**Interior active fluid ($\Omega_-$):**
$$\nabla \cdot \mathbf{u}^- = 0, \qquad -\nabla p^- + \eta \nabla^2 \mathbf{u}^- - a\,\nabla \cdot \mathbf{Q} = \mathbf{0}, \tag{1.1}$$
$$\tau_{\mathrm{LC}} \partial_t \mathbf{Q} = -\mathbf{Q} + \ell^2 \nabla^2 \mathbf{Q} + 2\lambda \tau_{\mathrm{LC}} \mathbf{E}^-, \tag{1.2}$$
where $\mathbf{E}^\pm = \frac{1}{2}\bigl(\nabla \mathbf{u}^\pm + (\nabla \mathbf{u}^\pm)^T\bigr)$ is the symmetric traceless strain-rate tensor, $\mathbf{Q}$ is symmetric and traceless ($\mathrm{Tr}\,\mathbf{Q} = 0$, preserved identically by Eq. (1.2)), $a = \eta / \tau_a > 0$ is the extensile active stress scale (active timescale $\tau_a = \eta / a$), $\tau_{\mathrm{LC}} > 0$ is the isotropic orientational relaxation time, and $\lambda > 0$ is the shear-alignment parameter.

*Convention map for Frank elasticity $K$*: In the single-constant Landau–de Gennes molecular field $\mathbf{H} = -A_0\mathbf{Q} + K\nabla^2\mathbf{Q}$ with rotational mobility $\Gamma_Q$ ($\tau_{\mathrm{LC}} = (\Gamma_Q A_0)^{-1}$), the nematic correlation length is $\ell = \sqrt{K / A_0} = \sqrt{D_Q \tau_{\mathrm{LC}}}$ where $D_Q = \Gamma_Q K$ (Sessa *et al.* Eq. (A2); in Varghese *et al.* $\mathbf{Q}_{\mathrm{V}} = \frac{1}{3}\mathbf{Q}$ rescales $2\lambda \to \frac{2}{3}\lambda$ and $a \to 3a_{\mathrm{V}}$, leaving the product $\alpha = \lambda \tau_{\mathrm{LC}} / \tau_a$ invariant; in Nejad & Yeomans, arXiv:2305.04018, and Soni *et al.*, arXiv:1904.01558, $\alpha$ maps identically to the bulk dimensionless activity $\zeta\lambda/(2\eta\Gamma_Q A_0)$ or $a'\mu/(\eta A)$).

**Exterior passive Newtonian fluid ($\Omega_+$):**
$$\nabla \cdot \mathbf{u}^+ = 0, \qquad -\nabla p^+ + \eta_{\mathrm{ext}} \nabla^2 \mathbf{u}^+ = \mathbf{0}, \tag{1.3}$$
with matched viscosity $\eta_{\mathrm{ext}} = \eta$ ($\mu_r \equiv \eta_{\mathrm{ext}}/\eta = 1$, keeping $\mu_r$ explicit in analytical formulas).

**Cauchy stress tensors:**
$$\mathbf{T}^- = -p^-\mathbf{I} + 2\eta\mathbf{E}^- - a\mathbf{Q}, \qquad \mathbf{T}^+ = -p^+\mathbf{I} + 2\eta_{\mathrm{ext}}\mathbf{E}^+. \tag{1.4}$$

### 1.2 Dimensionless Reduction and Bulk Activity Threshold

Scaling length by $\ell$, time by $\tau_{\mathrm{LC}}$, velocity by $\ell/\tau_{\mathrm{LC}}$, stress/pressure by $\eta/\tau_{\mathrm{LC}}$, and order parameter by $\mathbf{Q} = \lambda \widehat{\mathbf{Q}}$, Eqs. (1.1)–(1.4) depend **solely** on the two dimensionless material groups
$$\alpha \equiv \frac{\lambda \tau_{\mathrm{LC}}}{\tau_a}, \qquad \Gamma \equiv \frac{\gamma \tau_{\mathrm{LC}}}{\eta \ell}, \tag{1.5}$$
and dimensionless geometry $(R/\ell, H/\ell)$ (hereafter dropping hats so $\ell = \tau_{\mathrm{LC}} = \eta = 1$, $\sigma \equiv \omega\tau_{\mathrm{LC}}$):
$$\nabla\cdot\mathbf{u}^- = 0, \qquad -\nabla p^- + \nabla^2\mathbf{u}^- - \alpha\nabla\cdot\widehat{\mathbf{Q}} = \mathbf{0}, \qquad (\sigma + 1 - \nabla^2)\widehat{\mathbf{Q}} = 2\mathbf{E}^-. \tag{1.6}$$
In an unbounded 3D bulk fluid ($\mathbf{u}, \widehat{\mathbf{Q}} \propto e^{\sigma t + i\mathbf{k}\cdot\mathbf{r}}$, $\mathbf{k}\cdot\mathbf{u} = 0$), $\nabla\cdot(2\mathbf{E}) = \nabla^2\mathbf{u}$ gives $\eta_{\mathrm{eff}}^{\mathrm{bulk}}(\sigma, k) = 1 - \frac{\alpha}{\sigma + 1 + k^2} = 0$, i.e.
$$\sigma_{\mathrm{bulk}}(k) = \alpha - 1 - k^2. \tag{1.7}$$
Hence the **exact bulk activity threshold** is $\alpha_{\mathrm{bulk}} = 1$ ($\lambda\tau_{\mathrm{LC}}/\tau_a > 1$), with supercritical bulk wavenumber
$$\kappa_0 \equiv \frac{\sqrt{\alpha - 1}}{\ell} \qquad (\text{dimensionless } \kappa_0 = \sqrt{\alpha - 1}). \tag{1.8}$$

### 1.3 Boundary Conditions and 3D Interface Formulations

1. **No-slip plates ($z = \pm H/2$)**: $\mathbf{u}^\pm(r, \theta, \pm H/2, t) = \mathbf{0}$ for all $r > 0$.
2. **Plate conditions on $\mathbf{Q}$ ($r < R,\ z = \pm H/2$)**:
   - **(F) Free-anchoring / torque-free**: $\partial_z \mathbf{Q} = \mathbf{0}$;
   - **(D) Zero-order-parameter (Dirichlet)**: $\mathbf{Q} = \mathbf{0}$.
3. **Active–passive interface ($r = R + h(\theta, z, t)$)**:
   - Velocity continuity: $\mathbf{u}^- = \mathbf{u}^+$ at $r = R$;
   - Tangential stress continuity: $T_{r\theta}^- = T_{r\theta}^+$ and $T_{rz}^- = T_{rz}^+$ at $r = R$;
   - Neutral/free-anchoring $\mathbf{Q}$-condition: $\partial_r \mathbf{Q} = \mathbf{0}$ at $r = R$ (with Dirichlet $\mathbf{Q} = \mathbf{0}$ also verified);
   - Dynamic normal stress balance with exact 3D linearized Laplace curvature:
     $$T_{rr}^+ - T_{rr}^- = \Gamma\left(-\frac{h + \partial_\theta^2 h}{R^2} - \partial_z^2 h\right) = \Gamma\left(\frac{m^2 - 1}{R^2} h - \partial_z^2 h\right) \quad (h \propto \cos m\theta). \tag{1.9}$$
   - **Contact-line kinematics at $z = \pm H/2$**: Strict no-slip $\mathbf{u}(r, \theta, \pm H/2) = \mathbf{0}$ coupled to local kinematic advection $\partial_t h(\theta, z, t) = u_r(R, \theta, z, t)$ forces $h(\theta, \pm H/2, t) = 0$ (pinned contact line), whereas non-wetting PEGylated plates (Sessa *et al.*, Fig. 11) allow the droplet footprint to slide freely at a $90^\circ$ equilibrium angle. To ensure complete physical and mathematical coverage with zero modeling blind spots, we analyze and cross-verify **all three 3D formulations**:
     - **Model N** (non-wetting $90^\circ$ free contact angle $\partial_z h|_{z=\pm H/2} = 0$, local advection $\sigma h(z) = u_r(R, z)$ on $(-H/2, H/2)$, full 3D curvature (1.9)): retains $-\Gamma\partial_z^2 h$ on all vertically varying corrugations while giving zero vertical curvature on the sliding footprint mean mode $\bar{h}$;
     - **Model P** (strict no-slip pinned contact line $h|_{z=\pm H/2} = 0$, local advection $\sigma h(z) = u_r(R, z)$, full 3D curvature (1.9)): 100% compatible with strict no-slip;
     - **Model S** (direct 3D non-lubrication extension of Sessa *et al.*'s vertically uniform footprint $h(\theta, t)$ with $R_2 = \infty$, $\sigma h = \frac{1}{H}\int_{-H/2}^{H/2} u_r(R, z)\,dz$, and $T_{rr}^+ - T_{rr}^- = \Gamma\frac{m^2-1}{R^2}h$): recovers Sessa *et al.*'s thin-gap passive Hele–Shaw decay to $0.23\%$ ($R/H = 20$) and matches Models N/P throughout the confined regime, while we explicitly document why omitting $-\Gamma\partial_z^2 h$ admits an unphysical zero-tension vertical corrugation at large $H$ when $\alpha > 2$.

Crucially, **all purely shape-preserving modes ($u_r(R, z) \equiv 0$, $h \equiv 0$) — in particular the $m = 0$ azimuthal swirl mode — are 100% identical across Models N, P, and S**.

---

## 2. Theorem 1: Exact 3D Operator Structure, Energy Identities, Self-Adjointness, and Bifurcation Dichotomy

### 2.1 Exact 3D Bulk Factorization

Taking the divergence of Eq. (1.6)$_3$ (which commutes with $\nabla^2$ in $\mathbb{R}^3$) and using $\nabla\cdot(2\mathbf{E}^-) = \nabla^2\mathbf{u}^-$ yields
$$(\sigma + 1 - \nabla^2)(\nabla\cdot\widehat{\mathbf{Q}}) = \nabla^2\mathbf{u}^-.$$
Substituting $\nabla\cdot\widehat{\mathbf{Q}} = \alpha^{-1}(\nabla^2\mathbf{u}^- - \nabla p^-)$ from Eq. (1.6)$_2$ yields
$$(\sigma + 1 - \alpha - \nabla^2)\nabla^2\mathbf{u}^- = (\sigma + 1 - \nabla^2)\nabla p^-. \tag{2.1}$$
Taking the divergence and curl of (2.1) (with vorticity $\boldsymbol{\omega} = \nabla\times\mathbf{u}^-$) yields the exact decoupled 3D fourth-order hierarchy:
$$(\sigma + 1 - \nabla^2)\nabla^2 p^- = 0, \qquad (\nabla^2 + \kappa_\sigma^2)\nabla^2 \boldsymbol{\omega} = \mathbf{0}, \qquad \kappa_\sigma^2 \equiv \alpha - 1 - \sigma. \tag{2.2}$$
Thus every 3D interior eigenmode is a linear superposition of (i) passive-like harmonic Stokes modes ($\nabla^2\boldsymbol{\omega} = 0$, $\nabla^2 p^- = 0$), (ii) active-Helmholtz vortical modes ($(\nabla^2 + \kappa_\sigma^2)\boldsymbol{\omega} = 0$), and (iii) screened orientational boundary layers ($(\nabla^2 - \sigma - 1)\widehat{\mathbf{Q}}_{\mathrm{BL}} = 0$ with penetration depth $1/\sqrt{\sigma + 1}$).

### 2.2 Exact 3D Energy Identities and Consequences

**Theorem 1 (Energy Bounds, Real Spectrum for $h \equiv 0$, Hopf Equipartition, and Bifurcation Dichotomy).** Let $(\mathbf{u}^\pm, p^\pm, \widehat{\mathbf{Q}}, h)$ be any smooth 3D eigenmode of (1.6) with eigenvalue $\sigma = \sigma_R + i\sigma_I$ under plate BCs (F) or (D) and interface $\mathbf{Q}$-BC $\partial_r\mathbf{Q}=0$ or $\mathbf{Q}=0$, and define the viscous dissipation $\mathcal{D}[\mathbf{E}] \equiv \int_{\Omega_-} 2|\mathbf{E}^-|^2\,dV + \int_{\Omega_+} 2\mu_r |\mathbf{E}^+|^2\,dV \ge 0$ and capillary energy
$$\mathcal{E}_{\mathrm{cap}}[h] \equiv \frac{\Gamma R}{2}\int_{-H/2}^{H/2}\int_0^{2\pi} \left(\frac{|\partial_\theta h|^2 - |h|^2}{R^2} + |\partial_z h|^2\right) d\theta\,dz \tag{2.3}$$
(positive definite for all $m \ge 2$, and for $m = 0, 1$ below the Rayleigh–Plateau threshold). Then:

1. **Exact coupled identities**:
   $$\mathcal{D}[\mathbf{E}] + 2\sigma^*\,\mathcal{E}_{\mathrm{cap}}[h] = \alpha\int_{\Omega_-}\widehat{\mathbf{Q}}:(\mathbf{E}^-)^*\,dV, \tag{2.4a}$$
   $$(\sigma + 1)\|\widehat{\mathbf{Q}}\|^2 + \|\nabla\widehat{\mathbf{Q}}\|^2 = 2\int_{\Omega_-}\mathbf{E}^-:\widehat{\mathbf{Q}}^*\,dV. \tag{2.4b}$$
2. **Purely real spectrum & variational principle for all shape-preserving modes ($h \equiv 0$)**: Whenever $\mathcal{E}_{\mathrm{cap}}[h] = 0$ (including $m = 0$ swirl, rigid-interface modes $\Gamma = \infty$, and any mode with $u_r|_{r=R} = 0$), the right-hand side of (2.4a) is real positive; taking the conjugate and substituting into (2.4b) gives
   $$\sigma = \frac{(2/\alpha)\mathcal{D}[\mathbf{E}] - \|\widehat{\mathbf{Q}}\|^2 - \|\nabla\widehat{\mathbf{Q}}\|^2}{\|\widehat{\mathbf{Q}}\|^2} \in \mathbb{R} \qquad (\sigma_I \equiv 0). \tag{2.5}$$
   Equivalently, $\mathcal{S}: \widehat{\mathbf{Q}} \mapsto \mathbf{E}^-(\widehat{\mathbf{Q}})$ is self-adjoint positive semi-definite on $L^2(\Omega_-; \mathrm{Sym}_0(3))$, yielding the Rayleigh-quotient maximum growth rate
   $$\sigma_{\max} = \sup_{\widehat{\mathbf{Q}} \neq \mathbf{0}} \frac{2\alpha\langle \widehat{\mathbf{Q}}, \mathcal{S}\widehat{\mathbf{Q}}\rangle - \|\widehat{\mathbf{Q}}\|^2 - \|\nabla\widehat{\mathbf{Q}}\|^2}{\|\widehat{\mathbf{Q}}\|^2}. \tag{2.6}$$
   By the Stokes minimum-dissipation theorem, increasing $\mu_r = \eta_{\mathrm{ext}}/\eta$ strictly decreases $\langle \widehat{\mathbf{Q}}, \mathcal{S}\widehat{\mathbf{Q}}\rangle$, strictly stabilizing all shape-preserving modes.
3. **Universal growth-rate bound**: For every 3D eigenmode with real $\sigma > 0$ and $\mathcal{E}_{\mathrm{cap}}[h] \ge 0$,
   $$\sigma \le \alpha - 1 - \frac{\|\nabla\widehat{\mathbf{Q}}\|^2}{\|\widehat{\mathbf{Q}}\|^2} < \alpha - 1. \tag{2.7}$$
4. **Capillary–order equipartition for all oscillatory / Hopf modes ($\sigma_I \neq 0$)**: Eliminating $\int \mathbf{E}^-:\widehat{\mathbf{Q}}^*$ between (2.4a) and (2.4b) gives
   $$(\sigma + 1)\|\widehat{\mathbf{Q}}\|^2 + \|\nabla\widehat{\mathbf{Q}}\|^2 = \frac{2}{\alpha}\bigl(\mathcal{D}[\mathbf{E}] + 2\sigma\,\mathcal{E}_{\mathrm{cap}}[h]\bigr). \tag{2.8}$$
   Taking the imaginary part yields, whenever $\sigma_I \neq 0$:
   $$\frac{4}{\alpha}\mathcal{E}_{\mathrm{cap}}[h] = \|\widehat{\mathbf{Q}}\|^2 \quad \Longleftrightarrow \quad 4\lambda\,\mathcal{E}_{\mathrm{cap}}[h] = a\,\|\mathbf{Q}\|^2, \qquad \text{and} \qquad \frac{2}{\alpha}\mathcal{D}[\mathbf{E}] = \|\widehat{\mathbf{Q}}\|^2 + \|\nabla\widehat{\mathbf{Q}}\|^2. \tag{2.9}$$
   In particular, **no oscillatory or traveling-wave mode can exist without interfacial deformation ($h \not\equiv 0$)**.
5. **Stationary-vs-Hopf dichotomy for interfacial shape instability**: At any stationary ($\sigma = 0$) neutral point of a shape-deforming mode ($m \ge 2$), the kinematic condition $\sigma h = u_r|_{r=R}$ forces $u_r|_{r=R} = 0$ (or $\bar{u}_r|_{r=R} = 0$ in Model S). Consequently, $(\mathbf{u}^\pm, p^\pm, \widehat{\mathbf{Q}})$ satisfies the exact **rigid-interface ($\Gamma = \infty$)** eigenproblem at $\sigma = 0$, while $h$ is slaved to the stress jump via (1.9). Therefore:
   - The **stationary shape-instability neutral boundary $\mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}(R, H)$ is 100% independent of surface tension $\gamma$** (for every finite $\gamma > 0$), and exists for all $\alpha > 1$.
   - Any **$\gamma$-dependent** shape-instability neutral boundary $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}(R, H; \gamma)$ **must cross $\mathrm{Re}\,\sigma = 0$ via a Hopf bifurcation ($\sigma = \pm i\sigma_I \neq 0$)** obeying (2.9).

*Proof.* Dot Eq. (1.6)$_2$ with $(\mathbf{u}^-)^*$ over $\Omega_-$ and Eq. (1.3) with $(\mathbf{u}^+)^*$ over $\Omega_+$, integrate by parts using $\nabla\cdot\mathbf{u}^\pm = 0$, no-slip at $z = \pm H/2$, continuity of $\mathbf{u}$ and tangential stresses at $r = R$, and Eq. (1.9) with $u_r^* = \sigma^* h^*$. Integration by parts in $z$ of $-\int \partial_z^2 h\,h^*\,dz$ leaves zero boundary term for both Model P ($h|_{\pm H/2} = 0$) and Model N ($\partial_z h|_{\pm H/2} = 0$), yielding (2.4a). Contracting Eq. (1.6)$_3$ with $\widehat{\mathbf{Q}}^*$ over $\Omega_-$ and integrating by parts using $\partial_n\widehat{\mathbf{Q}} = 0$ or $\widehat{\mathbf{Q}} = 0$ on $\partial\Omega_-$ gives (2.4b). For (2.7), let $X = \bigl(\int_{\Omega_-} 2|\mathbf{E}^-|^2\bigr)^{1/2}$ and $Y = \|\widehat{\mathbf{Q}}\|$. When $\sigma \in \mathbb{R}_{>0}$ and $\mathcal{E}_{\mathrm{cap}} \ge 0$, Eq. (2.4a) and Cauchy–Schwarz give $X^2 \le \mathcal{D} + 2\sigma\mathcal{E}_{\mathrm{cap}} = \alpha\int\widehat{\mathbf{Q}}:\mathbf{E}^- \le \frac{\alpha}{\sqrt{2}} X Y$, hence $X \le \frac{\alpha}{\sqrt{2}} Y$. Substituting into (2.4b) gives $(\sigma + 1)Y^2 + \|\nabla\widehat{\mathbf{Q}}\|^2 = 2\int\mathbf{E}^-:\widehat{\mathbf{Q}} \le \sqrt{2} X Y \le \alpha Y^2$, proving (2.7). Claims (2), (4), and (5) follow directly from (2.4)–(2.8). $\square$

Suite 2 of [verify_all.py](verify_all.py) verifies the exact Hopf equipartition identity (2.9) directly on the computed 2D active Hopf eigenmode ($m = 2, R = 1.5, \alpha = 2.5, \Gamma = 0.5$, $\sigma = +0.03777 \pm 0.33375i$) to relative error **$4.32 \times 10^{-16}$**.

---

## 3. Theorem 2: Exact Identification of the 3D Internal-Circulation Eigenmode & Closed-Form Asymptotics

### 3.1 Exact Symmetry Decomposition and Decoupling of the $m = 0$ Azimuthal Swirl Mode

Rotational invariance around $z$ and vertical reflection $z \to -z$ decompose the full 3D linearized eigenproblem into decoupled sectors labeled by azimuthal harmonic $m \in \{0, 1, 2, \dots\}$ and vertical horizontal-velocity parity (`even`: $u_r, u_\theta, p$ even in $z$ and $u_z$ odd in $z$; `odd`: $u_r, u_\theta, p$ odd in $z$ and $u_z$ even in $z$). At $m = 0$, reflection $\theta \to -\theta$ further splits the system into:
1. **$m = 0$ Purely Azimuthal Swirl (Toroidal) Sector**: $\mathbf{u} = (0, u_\theta(r, z), 0)$, $p \equiv 0$, $h \equiv 0$, exciting solely $Q_{r\theta}(r, z)$ and $Q_{\theta z}(r, z)$.
2. **$m = 0$ Poloidal (Meridional Roll) Sector**: $\mathbf{u} = (u_r(r, z), 0, u_z(r, z))$, $p(r, z)$, exciting $(Q_{rr} - Q_{\theta\theta}, Q_{zz}, Q_{rz})$.

For the **$m = 0$ swirl sector**, defining $\mathcal{L}_\nu = \partial_r^2 + \frac{1}{r}\partial_r - \frac{\nu^2}{r^2}$, $D_+ = \partial_r - \frac{1}{r}$, and $D_- = \partial_r + \frac{2}{r}$ (which satisfy the exact intertwining identities $D_- D_+ = \mathcal{L}_1$ and $D_- \mathcal{L}_2 = \mathcal{L}_1 D_-$), the exact 3D system is:
$$(\mathcal{L}_1 + \partial_z^2) u_\theta^- = \alpha (D_- \widehat{Q}_{r\theta} + \partial_z \widehat{Q}_{\theta z}) \quad (r < R), \qquad (\mathcal{L}_1 + \partial_z^2) u_\theta^+ = 0 \quad (r > R), \tag{3.1a}$$
$$(\sigma + 1 - \mathcal{L}_2 - \partial_z^2)\widehat{Q}_{r\theta} = D_+ u_\theta^-, \qquad (\sigma + 1 - \mathcal{L}_1 - \partial_z^2)\widehat{Q}_{\theta z} = \partial_z u_\theta^-, \tag{3.1b}$$
with $u_\theta^\pm|_{z = \pm H/2} = 0$, $u_\theta^- = u_\theta^+$ and $D_+ u_\theta^- - \alpha \widehat{Q}_{r\theta} = \mu_r D_+ u_\theta^+$ at $r = R$, and plate/interface BCs on $(\widehat{Q}_{r\theta}, \widehat{Q}_{\theta z})$. Because $u_r \equiv 0$ and $T_{rr}^\pm \equiv 0$ identically everywhere, **$h \equiv 0$ identically for all $\gamma > 0$** in Models N, P, and S, and by Theorem 1 the spectrum is strictly real.

### 3.2 Exact Closed-Form Asymptotics of the $m = 0$ Swirl Neutral Curve

#### (a) Tall-Cylinder Limit ($H \gg R$, 2D Droplet)

Setting $\partial_z = 0$ gives $\widehat{Q}_{\theta z} \equiv 0$ and $D_-(D_+ u_\theta^- - \alpha \widehat{Q}_{r\theta}) = 0$. Regularity at $r = 0$ forces the integration constant to vanish identically:
$$D_+ u_\theta^- = \alpha \widehat{Q}_{r\theta} \quad \forall r \in [0, R) \implies T_{r\theta}^-(R) = D_+ u_\theta^-(R) - \alpha \widehat{Q}_{r\theta}(R) \equiv 0. \tag{3.2}$$
This reflects exact angular-momentum conservation: without plates to absorb torque, the internal active stress cannot exert a net torque on the exterior passive fluid. Since the decaying exterior solution $u_\theta^+(r) = C/r$ has $T_{r\theta}^+(R) = -2\mu_r C/R^2$, matching $T_{r\theta}^+(R) = T_{r\theta}^-(R) = 0$ forces **$u_\theta^+(r) \equiv 0$ and $u_\theta^-(R) = 0$** (the exterior fluid is completely quiescent!). Substituting (3.2) into (3.1b) gives $(\mathcal{L}_2 + \kappa_\sigma^2)\widehat{Q}_{r\theta} = 0$, whose exact regular solution is
$$\widehat{Q}_{r\theta}(r) = A\,J_2(\kappa_\sigma r), \qquad u_\theta^-(r) = \frac{\alpha A}{\kappa_\sigma}\left(\frac{r}{R}J_1(\kappa_\sigma R) - J_1(\kappa_\sigma r)\right). \tag{3.3}$$
Imposing the interface anchoring BC at $r = R$ and setting $\sigma = 0$ ($\kappa_0 = \sqrt{\alpha - 1}/\ell$) yields the **exact 2D vertical asymptote**:
$$R_{\mathrm{swirl}}^{\mathrm{2D}} = \begin{cases} \dfrac{j'_{2,1}\,\ell}{\sqrt{\alpha - 1}} \approx \dfrac{3.0542369282\,\ell}{\sqrt{\alpha - 1}}, & \text{free-anchoring interface } (\partial_r \mathbf{Q}|_{r=R} = 0), \\[10pt] \dfrac{j_{2,1}\,\ell}{\sqrt{\alpha - 1}} \approx \dfrac{5.1356223018\,\ell}{\sqrt{\alpha - 1}}, & \text{Dirichlet interface } (\mathbf{Q}|_{r=R} = 0). \end{cases} \tag{3.4}$$
Since $j'_{2,1} < j_{1,1} \approx 3.8317$, $u_\theta^-(r)$ has a single sign on $(0, R)$: a coherent single-vortex rotation inside a stationary circular rim. (At finite $H$, the no-slip plates absorb torque, allowing $u_\theta^+(r, z) \neq 0$ to decay exponentially as $K_1(\pi r/H)$.)

#### (b) Wide-Droplet Limit ($R \gg H$, 3D Slab) and the Dirichlet Cellular Swirl Discovery

In the wide-droplet limit $R \gg H$, localizing on a horizontal wavevector $k_h$ in the infinite slab $|z| < H/2$ separates toroidal ($\mathbf{u} = (0, u(z), 0)e^{ik_h x}, p = 0$) from poloidal ($\mathbf{u} = (u_x(z), 0, u_z(z))e^{ik_h x}$) modes:

- **Free-anchoring plates (F, $\partial_z\mathbf{Q}|_{z=\pm H/2} = 0$)**: For $k_h = 0$, integrating $u'' = \alpha \widehat{Q}_{yz}'$ once with even $u(z)$ (odd $\widehat{Q}_{yz}(z)$) gives $u' = \alpha\widehat{Q}_{yz}$ and $(\partial_z^2 + \kappa_\sigma^2)\widehat{Q}_{yz} = 0$. The fundamental mode $\widehat{Q}_{yz} = \sin(\pi z/H)$, $u \propto \cos(\pi z/H)$ automatically satisfies $\partial_z\widehat{Q}_{yz}(\pm H/2) = 0$ and gives the exact global minimum over all $k_h \ge 0$, all parities, and both toroidal/poloidal sectors (Suite 4):
  $$H_{\mathrm{flow}}^{\mathrm{F}}(\infty) = \frac{\pi \ell}{\sqrt{\alpha - 1}}, \qquad \alpha_c^{\mathrm{slab,F}}(H) = 1 + \left(\frac{\pi\ell}{H}\right)^2. \tag{3.5}$$
  (Odd-$u$ toroidal shear has threshold $2\pi\ell/\sqrt{\alpha - 1}$, while poloidal rolls have strictly higher thresholds.)

- **Zero-order-parameter plates (D, $\mathbf{Q}|_{z=\pm H/2} = 0$)**: At $k_h = 0$, odd $\widehat{Q}_{yz}$ vanishing at $z = \pm H/2$ requires $\widehat{Q}_{yz} = \sin(2\pi z/H)$, $u \propto 1 + \cos(2\pi z/H)$, yielding $\kappa_0 H = 2\pi \approx 6.2832$ (while odd-$u$ shear obeys $\tan(\kappa_0 H/2)/(\kappa_0 H/2) = 1/\alpha$, with $\kappa_0 H \in (2\pi, 8.9868)$). **Crucially, however, in 3D the $k_h = 0$ mode is NOT the most unstable Dirichlet mode!** At nonzero horizontal wavenumber $k_h > 0$, toroidal flow couples to the **even-in-$z$** in-plane component $\widehat{Q}_{xy}$ (cylindrical $\widehat{Q}_{r\theta}$), which vanishes at $z = \pm H/2$ with only $k_z = \pi/H$ instead of $2\pi/H$. Minimizing over $k_h$ reveals a **finite-wavelength cellular/ring-vortex toroidal instability** (Suite 4: at $H = 5\ell$, minimum at $k_h^* H = 2.6585$ with $\alpha_c = 2.2884$, $\kappa_0 H = 5.6754 < 2\pi = 6.2832$, vs $k_h = 0$ value $\alpha_c = 2.5791$). Moreover, in finite droplets with free-anchoring lateral interface ($\partial_r\mathbf{Q}|_{r=R} = 0$), the droplet rim further relaxes the radial gradient around $R/H \approx 1.5$, producing a converged **non-monotonic edge-enhanced dip** ($\alpha_c(R=4, H=4) = 2.73674 > \alpha_c(R=6, H=4) = 2.70729 < \alpha_c(R=32, H=4) = 2.85910$, Suite 4), implying a narrow re-entrant swirling window in $R$ for $\alpha \in (2.71, 2.87)$ at $H = 4\ell$.

### 3.3 Exact $H \to \infty$ $m = 1$ Axial Dipolar Shear Mode and Complete 8-Sector 3D Mode Competition

Before concluding that $m = 0$ swirl is the first internal-flow eigenmode, we compete **all eight 3D shape-preserving symmetry sectors** ($m = 0$ swirl even/odd, $m = 0$ poloidal even/odd, $m = 1$ even/odd, $m = 2$ even/odd). This reveals a striking exact tall-column eigenmode:

**Proposition (Exact $m = 1$ Uniform Axial Shear Mode in an Infinite Cylinder).** In the tall-cylinder limit ($H \to \infty$, $\partial_z = 0$) with free interface anchoring ($\partial_r\mathbf{Q}|_{r=R} = 0$), the purely axial $m = 1$ perturbation
$$u_r = u_\theta = p = h \equiv 0, \qquad u_z^-(r, \theta) = \dot{\gamma} r\cos\theta = \dot{\gamma} x, \qquad u_z^+(r, \theta) = \dot{\gamma}\frac{R^2}{r}\cos\theta, \qquad \widehat{Q}_{xz} = \frac{\dot{\gamma}}{\sigma + 1} = \text{const} \tag{3.6}$$
satisfies every bulk PDE, $\nabla^2\mathbf{Q} = 0$ (zero Frank elastic cost!), $\partial_r\mathbf{Q}|_{r=R} = 0$, velocity continuity, and tangential stress continuity $T_{rz}^- = T_{rz}^+$ with the **exact closed-form dispersion relation** independent of $R$ and $\ell$:
$$\sigma = \frac{\alpha}{1 + \mu_r} - 1 \quad \Longrightarrow \quad \alpha_c^{\mathrm{axial}, m=1}(H \to \infty) = 1 + \mu_r = 2 \quad (\mu_r = 1). \tag{3.7}$$
A second (non-uniform) $m = 1$ axial branch with $u_z^- = A J_1(\kappa_0 r) + B r$ and boundary-layer amplitude $C(I_0, -I_2)$ obeys the exact transcendental equation
$$J_2'(\kappa_0 R)\,I_1(R) + J_1(\kappa_0 R)\,I_2'(R) = 0, \tag{3.8}$$
whose smallest positive root lies strictly in $(j'_{2,1}, j_{1,1}) = (3.05424, 3.83171)$ for all $R > 0$ (Suite 5: $\kappa_0 R = 3.3920, 3.4266, 3.4826$ at $R = 1, 3, 10$), hence **strictly above** the $m = 0$ swirl threshold $j'_{2,1} = 3.05424$.

Combining this with our full 3D pole-regular helical spectral competition across all 8 sectors (Suite 5, Table 1 below) establishes **Theorem 2**:

| $R/\ell$ | $H/\ell$ | $R/H$ | $m{=}0$ swirl (e) | $m{=}0$ swirl (o) | $m{=}0$ pol (e) | $m{=}0$ pol (o) | $m{=}1$ (e) | $m{=}1$ (o) | $m{=}2$ (e) | $m{=}2$ (o) | **Winner** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| **Free plates ($\partial_z\mathbf{Q}=0$)** | | | | | | | | | | | |
| 1.0 | 20.0 | 0.05 | 10.3340 | 10.3553 | 5.7181 | 5.3243 | 2.6535 | **2.2350** | 6.9017 | 7.1081 | $m{=}1$ axial roll (o) |
| 2.0 | 10.0 | 0.20 | 3.3641 | 3.5065 | 4.0977 | **2.8789** | 3.2014 | 3.0797 | 5.2864 | 4.2257 | $m{=}0$ poloidal roll (o) |
| 3.0 | 9.0 | 0.33 | **2.0879** | 2.3201 | 3.5778 | 2.6020 | 2.3149 | 2.1151 | 3.3810 | 3.1925 | **$m{=}0$ swirl (e)** |
| 4.0 | 8.0 | 0.50 | **1.6595** | 2.0092 | 2.9077 | 2.4500 | 2.3161 | 1.7389 | 2.7463 | 2.3450 | **$m{=}0$ swirl (e)** |
| 4.0 | 4.0 | 1.00 | **1.8929** | 3.5304 | 5.9828 | 3.1350 | 2.6274 | 2.9733 | 3.3275 | 3.1160 | **$m{=}0$ swirl (e)** |
| 8.0 | 4.0 | 2.00 | **1.6147** | 3.4233 | 5.9920 | 2.9573 | 1.7528 | 2.9059 | 1.9260 | 2.9396 | **$m{=}0$ swirl (e)** |
| **Dirichlet plates ($\mathbf{Q}=0$)** | | | | | | | | | | | |
| 1.0 | 20.0 | 0.05 | 10.3414 | 10.3810 | 5.7311 | 5.3263 | 2.7268 | **2.2494** | 6.9344 | 7.2646 | $m{=}1$ axial roll (o) |
| 2.0 | 10.0 | 0.20 | 3.4192 | 3.6910 | 4.4544 | **2.9403** | 3.3941 | 3.2644 | 5.4205 | 4.3966 | $m{=}0$ poloidal roll (o) |
| 3.0 | 9.0 | 0.33 | **2.1759** | 2.5921 | 4.0460 | 2.7744 | 2.5895 | 2.2764 | 3.6580 | 3.3622 | **$m{=}0$ swirl (e)** |
| 4.0 | 8.0 | 0.50 | **1.8009** | 2.3974 | 3.3909 | 2.7636 | 2.5404 | 2.0446 | 3.0584 | 2.5803 | **$m{=}0$ swirl (e)** |
| 4.0 | 4.0 | 1.00 | **2.7367** | 5.0119 | 7.3392 | 4.8039 | 3.4138 | 4.4698 | 4.0876 | 4.6075 | **$m{=}0$ swirl (e)** |
| 8.0 | 4.0 | 2.00 | **2.7818** | 4.7699 | 6.8028 | 4.6460 | 2.8414 | 4.5644 | 2.9190 | 4.5924 | **$m{=}0$ swirl (e)** |

*Table 1: Exact 3D critical activities $\alpha_c(R, H)$ across all eight shape-preserving ($u_r|_{r=R} = 0$) symmetry sectors (Suite 5 of [verify_all.py](verify_all.py)).*

**Summary of Theorem 2**:
- For **all $1 < \alpha \le 2$**, the **3D $m = 0$ even-parity azimuthal swirl mode** is the unique first internal-flow eigenmode across the **entire** $(R, H)$ plane (since the $m = 1$ uniform axial roll requires $\alpha > 2$ and its non-uniform Branch-2 root exceeds $j'_{2,1}$).
- For **$\alpha > 2$**, the **3D $m = 0$ even-parity azimuthal swirl mode** remains the unique global winner throughout the **entire plate-confined regime $R/H \gtrsim 0.33$** — covering every physically squeezed non-wetting droplet ($R \ge H/2$) and every wide droplet ($R \gg H$) — for both free-anchoring and Dirichlet plates (and also for Dirichlet interface anchoring $\mathbf{Q}|_{r=R} = 0$, Suite 8: $\alpha_c^{\mathrm{swirl}} = 2.7833 < \alpha_c^{m=2} = 4.2940$ at $R = H = 4\ell$). Only in ultra-slender tall columns ($R/H \lesssim 0.25$, approaching or exceeding the passive Rayleigh–Plateau cylinder limit $H = \pi R$) do vertical convective rolls ($m = 0$ odd poloidal around $R/H \approx 0.20$, then $m = 1$ odd axial dipolar roll for $R/H \lesssim 0.12$) overtake azimuthal swirl.

---

## 4. Theorem 3: Neutral Stability Boundaries $\mathcal{C}_{\mathrm{flow}}(R, H)$ vs $\mathcal{C}_{\mathrm{shape}}(R, H)$ and the Shape-Stable Flow Region $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}}$

### 4.1 Exact Numerical Method (Pole-Regular Helical Spin-Factored $\mathbb{P}_M - \mathbb{P}_{M-2}$ 3D Spectral Collocation)

To compute the exact coupled 3D interior–exterior Stokes + 5-component traceless $\mathbf{Q}$ + deformable interface spectrum without thin-gap lubrication, we introduce real helical spin-weighted fields for each azimuthal mode $m \ge 1$:
$$U_\pm = \frac{U_r \pm U_\theta}{2} \sim \rho^{m\pm 1}, \quad U_z, P \sim \rho^m, \quad Q_\pm = \frac{Q_1 \pm Q_2}{2} \sim \rho^{m\pm 2}\text{ (or }\rho^{|m-2|}\text{)}, \quad Q_3 = Q_{zz} \sim \rho^m, \quad Q_{4\pm} = \frac{Q_{rz}\pm Q_{\theta z}}{2} \sim \rho^{m\pm 1},$$
where $\rho = r/R \in (0, 1]$, $Q_1 = \frac{1}{2}(Q_{rr} - Q_{\theta\theta})$, $Q_2 = Q_{r\theta}$, and each smooth interior amplitude $g_\nu(\rho, z) = \rho^{-\nu} f_\nu(\rho, z)$ is represented on parity-folded Chebyshev–Gauss–Lobatto nodes in $\rho$ and $z$. This diagonalizes every vector/tensor Laplacian analytically, removes all $1/\rho^2$ coordinate singularities identically (zero spurious pole modes for all $m \ge 1$, verified in Suite 1 to $|\nabla\cdot\mathbf{u}| \sim 10^{-13}$ and $|\nabla\cdot(2\mathbf{E}) - \nabla^2\mathbf{u}| \sim 10^{-11}$), pairs $\mathbb{P}_M - \mathbb{P}_{M-2}$ staggered vertical pressure nodes to eliminate all spurious checkerboard pressure modes, maps the infinite passive exterior $r \in [R, \infty)$ algebraically via $r = R + L_{\mathrm{map}}(1-\xi)/(1+\xi)$ (zero outer-wall truncation), and applies Schur-complement Stokes pre-factorization $\mathbf{v} = \alpha U_Q \mathbf{Q} + \Gamma U_h h$ to reduce the generalized eigenproblem to a well-conditioned standard eigenproblem.

### 4.2 Exact 2D ($H \to \infty$) Two-Branch Envelope

In the tall-cylinder limit ($H \to \infty$), our exact 2D solver (Suite 3, verified to $6 \times 10^{-15}$ on the exact passive 2D relaxation rate $\sigma = -\Gamma m / (4R)$) reveals the exact two-branch structure of the $m = 2$ shape-instability critical radius $R_c^{(2)}(\alpha, \Gamma)$:

| $\alpha$ | $R_{\mathrm{swirl}}^{\mathrm{2D}}$ | $R_c^{(2)}$ ($\Gamma = 0.1$) | $R_c^{(2)}$ ($\Gamma = 0.5$) | $R_c^{(2)}$ ($\Gamma = 2.0$) | $R_c^{(2)}$ ($\Gamma = 10.0$) | $R_c^{(2),\mathrm{stat}}$ ($\Gamma = \infty$) |
|---:|---:|---:|---:|---:|---:|---:|
| 1.6 | 3.9430 | 7.747 ($0.00i$) | 7.747 ($0.00i$) | 7.747 ($0.00i$) | 7.747 ($0.00i$) | 7.747 ($0.00i$) |
| 2.0 | 3.0542 | 5.860 ($0.00i$) | 5.860 ($0.00i$) | 5.860 ($0.00i$) | 5.860 ($0.00i$) | 5.860 ($0.00i$) |
| 2.5 | 2.4938 | **0.200** ($0.41i$) | **1.021** ($0.41i$) | 4.619 ($0.00i$) | 4.619 ($0.00i$) | 4.619 ($0.00i$) |
| 3.5 | 1.9317 | **0.067** ($0.65i$) | **0.334** ($0.65i$) | **1.424** ($0.60i$) | 3.176 ($0.00i$) | 3.176 ($0.00i$) |

*Table 2: Exact 2D ($H \to \infty$) neutral radii $R_{\mathrm{swirl}}^{\mathrm{2D}}$ vs $R_c^{(2)}$ (with $|\mathrm{Im}\,\sigma|$ at onset in parentheses; bold denotes Hopf shape-first onset $R_c^{(2)} < R_{\mathrm{swirl}}^{\mathrm{2D}}$, Suite 3).*

When $\ell = 0$ and $\alpha > 2$, replacing $\eta_{\mathrm{in}} \to \eta_{\mathrm{eff}}(\sigma)$ in the exact 2D matched-viscosity dispersion $\sigma = -\frac{\Gamma m}{2R(\eta_{\mathrm{eff}}(\sigma) + 1)}$ gives the exact closed-form 2D Hopf threshold
$$R_c^{\mathrm{2D,Hopf}}(\ell = 0) = \frac{\Gamma m}{2(\alpha - 2)} \quad \xrightarrow{m=2} \quad \frac{\Gamma}{\alpha - 2}, \tag{4.1}$$
matching Suite 3 at small $\Gamma$ to $0.1\%$ ($\Gamma = 0.1, \alpha = 2.5 \implies 0.200$; $\Gamma = 0.1, \alpha = 3.5 \implies 0.0667$). Comparing (4.1) with (3.4) yields the **exact 2D crossover capillary parameter** $\Gamma_{\mathrm{cross}}^{\mathrm{2D}}(\alpha)$ above which swirl precedes shape instability even at $H \to \infty$:
$$\Gamma_{\mathrm{cross}}^{\mathrm{2D}}(\alpha) \approx \frac{j'_{2,1}(\alpha - 2)}{\sqrt{\alpha - 1}} \quad \left(\text{exact }\ell > 0\text{: }\Gamma_{\mathrm{cross}}^{\mathrm{2D}}(2.5) \approx 1.15,\ \Gamma_{\mathrm{cross}}^{\mathrm{2D}}(3.5) \approx 2.65\right). \tag{4.2}$$

### 4.3 Full 3D Neutral Stability Boundaries $\mathcal{C}_{\mathrm{flow}}(R, H)$ and $\mathcal{C}_{\mathrm{shape}}(R, H)$

In full 3D (Suites 6–7 of [verify_all.py](verify_all.py)), the neutral stability boundary for growing interfacial shape deformations $\mathcal{C}_{\mathrm{shape}}(R, H)$ is the lower envelope over $m \ge 2$ of the stationary branch $\mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}(R, H)$ (driven by 3D internal shear coupling to the interface, $\gamma$-independent) and the active-capillary Hopf branch $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}(R, H; \Gamma)$ (driven by active reduction of effective viscosity below $-\eta_{\mathrm{ext}}$, $\gamma$-dependent):

#### Regime I: $1 < \alpha \le 2$ (Illustrated at $\alpha = 1.6$)

| Plate BC | $H/\ell$ | $R_{\mathrm{flow}}/\ell$ ($m{=}0$ swirl) | $R_{\mathrm{shape}}^{\mathrm{stat}}/\ell$ ($m{=}2$) | $R_{\mathrm{shape}}$ ($\Gamma = 0.5$) | $R_{\mathrm{shape}}$ ($\Gamma = 10.0$) | Ratio $R_{\mathrm{shape}}/R_{\mathrm{flow}}$ |
|:---|---:|---:|---:|---:|---:|---:|
| Free ($\partial_z\mathbf{Q}=0$) | 4.30 | 6.128 | 13.657 | 13.657 ($0.00i$) | 13.657 ($0.00i$) | 2.23 |
| Free | 5.20 | 4.839 | 9.937 | 9.937 ($0.00i$) | 9.937 ($0.00i$) | 2.05 |
| Free | 7.00 | 4.333 | 8.671 | 8.671 ($0.00i$) | 8.671 ($0.00i$) | 2.00 |
| Free | 11.00 | 4.097 | 8.097 | 8.097 ($0.00i$) | 8.096 ($0.00i$) | 1.98 |
| Free | 20.00 | 3.996 | 6.234 | 6.234 ($0.00i$) | 6.234 ($0.00i$) | 1.56 |
| Dirichlet ($\mathbf{Q}=0$) | 8.20 | 5.069 | 10.788 | 10.788 ($0.00i$) | 10.788 ($0.00i$) | 2.13 |
| Dirichlet | 10.50 | 4.407 | 8.873 | 8.873 ($0.00i$) | 8.873 ($0.00i$) | 2.01 |
| Dirichlet | 15.00 | 4.119 | 8.049 | 8.049 ($0.00i$) | 8.049 ($0.00i$) | 1.95 |
| Dirichlet | 22.00 | 4.015 | 6.368 | 6.368 ($0.00i$) | 6.368 ($0.00i$) | 1.59 |

*Table 3: Exact 3D neutral curves in Regime I ($\alpha = 1.6$, Model N, Suite 6). Note: at large $H$ ($H = 20\ell$), $R_{\mathrm{shape}}^{\mathrm{stat}}$ dips below the purely 2D value $7.747$ because 3D $m = 2$ modes recruit vertical $u_z$ rolls, while remaining strictly $> 1.55\,R_{\mathrm{flow}}$.*

In **Regime I ($1 < \alpha \le 2$)**, for **every** $\Gamma > 0$ and both plate BCs:
- $\mathcal{C}_{\mathrm{shape}}(R, H) = \mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}(R, H)$ is strictly stationary ($\mathrm{Im}\,\sigma = 0$) and $\gamma$-independent.
- $\mathcal{C}_{\mathrm{flow}}(R, H) = \mathcal{C}_{\mathrm{flow}}^{\mathrm{swirl}}(R, H)$ lies strictly below-left of $\mathcal{C}_{\mathrm{shape}}(R, H)$ everywhere in the $(R, H)$ plane.
- Hence the shape-stable internal-flow region is the entire unbounded band
  $$\mathcal{R}_{\mathrm{flow}<\mathrm{shape}} = \bigl\{(R, H) : H > H_{\mathrm{flow}}(\infty),\ R_{\mathrm{flow}}(H) < R < R_{\mathrm{shape}}^{\mathrm{stat}}(H)\bigr\}, \tag{4.3}$$
  which has width $\Delta R \sim R_{\mathrm{flow}}(H)$ for $H \gtrsim H_{\mathrm{flow}}(\infty)$ and narrows asymptotically as $H_{\mathrm{shape}}^{\mathrm{stat}}(R) - H_{\mathrm{flow}}(R) = \mathcal{O}(R^{-2})$ as $R \to \infty$ (where both stationary curves approach the slab asymptote $H_{\mathrm{flow}}(\infty)$ from above).

#### Regime II: $\alpha > 2$ (Illustrated at $\alpha = 2.5$ and $\alpha = 3.5$)

| Case ($\alpha$, Plate BC, Model) | $H/\ell$ | $R_{\mathrm{flow}}/\ell$ | $R_{\mathrm{stat}}/\ell$ | $\Gamma = 0.2$ | $\Gamma = 0.5$ | $\Gamma = 2.0$ | $\Gamma = 10.0$ |
|:---|---:|---:|---:|---:|---:|---:|---:|
| $\alpha = 2.5$, Free, Model N | 2.75 | 3.260 | 7.048 | 7.048 ($0.00i$) | 7.048 ($0.00i$) | 7.048 ($0.00i$) | 7.048 ($0.00i$) |
| | 3.30 | 2.871 | 5.833 | 5.833 ($0.00i$) | 5.833 ($0.00i$) | 5.833 ($0.00i$) | 5.833 ($0.00i$) |
| | 4.20 | 2.677 | 5.290 | 5.267 ($0.01i$) | 5.274 ($0.01i$) | 5.290 ($0.00i$) | 5.291 ($0.00i$) |
| | 5.50 | 2.590 | 5.035 | 5.010 ($0.01i$) | 5.021 ($0.01i$) | 5.034 ($0.00i$) | 5.035 ($0.00i$) |
| | 7.50 | 2.547 | 4.850 | 4.823 ($0.01i$) | 4.839 ($0.01i$) | 4.850 ($0.00i$) | 4.850 ($0.00i$) |
| | 11.00 | 2.521 | 3.873 | **0.563** ($0.35i$) | 3.873 ($0.00i$) | 3.873 ($0.00i$) | 3.873 ($0.00i$) |
| | 18.00 | 2.506 | 3.738 | **0.452** ($0.39i$) | **1.583** ($0.33i$) | 3.738 ($0.00i$) | 3.738 ($0.00i$) |
| | 28.00 | 2.499 | 3.735 | **0.421** ($0.40i$) | **1.153** ($0.39i$) | 3.735 ($0.00i$) | 3.735 ($0.00i$) |
| $\alpha = 2.5$, Dirichlet, Model N | 5.00 | 3.220 | 6.804 | 6.804 ($0.00i$) | 6.804 ($0.00i$) | 6.804 ($0.00i$) | 6.804 ($0.00i$) |
| | 6.20 | 2.826 | 5.613 | 5.613 ($0.00i$) | 5.613 ($0.00i$) | 5.613 ($0.00i$) | 5.613 ($0.00i$) |
| | 8.50 | 2.627 | 5.024 | 5.009 ($0.01i$) | 5.022 ($0.00i$) | 5.024 ($0.00i$) | 5.024 ($0.00i$) |
| | 13.00 | 2.540 | 3.968 | **0.581** ($0.36i$) | 3.968 ($0.00i$) | 3.968 ($0.00i$) | 3.968 ($0.00i$) |
| | 22.00 | 2.508 | 3.760 | **0.442** ($0.40i$) | **1.280** ($0.37i$) | 3.760 ($0.00i$) | 3.760 ($0.00i$) |
| $\alpha = 3.5$, Free, Model N | 2.10 | 2.454 | 5.238 | — | 5.238 ($0.00i$) | 5.238 ($0.00i$) | 5.238 ($0.00i$) |
| | 2.70 | 2.139 | 4.251 | — | 4.237 ($0.01i$) | 4.251 ($0.00i$) | 4.251 ($0.00i$) |
| | 3.80 | 2.007 | 3.850 | — | 3.833 ($0.01i$) | 3.850 ($0.00i$) | 3.850 ($0.00i$) |
| | 5.50 | 1.965 | 3.643 | — | **0.446** ($0.56i$) | 3.643 ($0.00i$) | 3.643 ($0.00i$) |
| | 8.50 | 1.948 | 2.940 | — | **0.383** ($0.60i$) | 2.939 ($0.00i$) | 2.940 ($0.00i$) |
| | 14.00 | 1.939 | 2.817 | — | **0.356** ($0.63i$) | 2.817 ($0.00i$) | 2.817 ($0.00i$) |
| $\alpha = 3.5$, Free, **Model P** | 2.70 | 2.139 | 4.251 | — | 4.251 ($0.00i$) | 4.251 ($0.00i$) | 4.251 ($0.00i$) |
| | 5.50 | 1.965 | 3.643 | — | **0.442** ($0.57i$) | 3.643 ($0.00i$) | 3.643 ($0.00i$) |
| | 14.00 | 1.939 | 2.817 | — | **0.355** ($0.63i$) | 2.817 ($0.00i$) | 2.817 ($0.00i$) |

*Table 4: Exact 3D neutral radii $R_{\mathrm{flow}}(H)$ ($m = 0$ swirl) and $R_{\mathrm{shape}}(H)$ ($m = 2$, with $|\mathrm{Im}\,\sigma|$ at onset) in Regime II ($\alpha = 2.5, 3.5$, Suite 7). Bold entries mark the Hopf shape-first lobe $R_{\mathrm{shape}}^{\mathrm{Hopf}} < R_{\mathrm{flow}}$. Notice Model N and Model P agree to $< 1\%$ on both branches.*

### 4.4 Exact Characterization of $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}} \subset (R, H)$ and Reconciliation with Sessa *et al.* (2026)

From Tables 2–4 and Theorems 1–2, the exact region $\mathcal{R}_{\mathrm{flow}<\mathrm{shape}}$ of the $(R, H)$ plane in which spontaneous internal circulation sets in strictly before interfacial shape instability is completely determined:

1. **Always non-empty for every supercritical material parameter set $(\alpha > 1, \Gamma > 0)$**:
   - In **Regime I ($1 < \alpha \le 2$)** or **Regime II with $\Gamma > \Gamma_{\mathrm{cross}}(\alpha)$**:
     $$\mathcal{R}_{\mathrm{flow}<\mathrm{shape}} = \bigl\{(R, H) : H > H_{\mathrm{flow}}(\infty),\ R_{\mathrm{flow}}(H) < R < R_{\mathrm{shape}}^{\mathrm{stat}}(H)\bigr\}$$
     forms an unbounded band separating $\mathcal{C}_{\mathrm{flow}}$ and $\mathcal{C}_{\mathrm{shape}}$ across all gap heights $H > H_{\mathrm{flow}}(\infty)$.
   - In **Regime II with low surface tension ($\alpha > 2,\ \Gamma < \Gamma_{\mathrm{cross}}(\alpha)$)**: The Hopf capillary branch $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}$ is suppressed by Frank elasticity below a minimum gap $H_{\mathrm{Hopf}}^{\min}(\alpha, \Gamma)$ (bounded below in the wide-gap lubrication+Frank limit by $\pi\ell/\sqrt{\alpha/2 - 1}$ for free plates, e.g. $2\pi\ell = 6.28\ell$ at $\alpha = 2.5$, and shifted upward by finite-$R$ 3D viscous drag to $H_\times \approx 9\text{–}10\ell$ at $\Gamma = 0.2$ and $H_\times \approx 14\ell$ at $\Gamma = 0.5$ for $\alpha = 2.5$, or $H_\times \approx 4.5\ell$ at $\Gamma = 0.5$ for $\alpha = 3.5$). Above $H_\times$, $\mathcal{C}_{\mathrm{shape}}^{\mathrm{Hopf}}$ crosses to the left of $\mathcal{C}_{\mathrm{flow}}^{\mathrm{swirl}}$, creating a **shape-first Hopf lobe** ($H > H_\times$, $R_{\mathrm{shape}}^{\mathrm{Hopf}}(H) < R < R_{\mathrm{flow}}(H)$). Below $H_\times$, internal $m = 0$ swirl **still precedes interfacial shape instability** throughout the entire confined band
     $$\mathcal{R}_{\mathrm{flow}<\mathrm{shape}} = \bigl\{(R, H) : H_{\mathrm{flow}}(\infty) < H < H_\times(\alpha, \Gamma),\ R_{\mathrm{flow}}(H) < R < R_{\mathrm{shape}}(H)\bigr\}, \tag{4.4}$$
     whose vertical span extends at least across the elastic-gap window $H \in \bigl(\frac{\pi\ell}{\sqrt{\alpha - 1}},\ \frac{\pi\ell}{\sqrt{\alpha/2 - 1}}\bigr)$ (free plates, a factor $\sqrt{\frac{2(\alpha-1)}{\alpha-2}} > \sqrt{2}$ in gap height!).

2. **Experimental parameters of Sessa *et al.* (2026)**: For the PEG/Dextran microtubule–kinesin droplets of Sessa *et al.* (*Phys. Rev. Research* **8**, 013120, 2026, Appendix A.3: $\tau_a = 0.39\,\mathrm{s}$, $\tau_{\mathrm{LC}} = 0.86\,\mathrm{s}$, $\lambda = 1 \implies \alpha \approx 2.21$, $\gamma/\eta = 12.4\,\mu\mathrm{m/s}$, $\ell \sim 10\text{–}25\,\mu\mathrm{m}$), we obtain $\Gamma = (\gamma/\eta)\tau_{\mathrm{LC}}/\ell \approx 0.4\text{–}1.1$, placing the experiment directly across the crossover where **thin-gap droplets with $R \in (R_{\mathrm{flow}}(H), R_{\mathrm{shape}}(H))$ and $H \in (H_{\mathrm{flow}}, H_\times)$ spontaneously circulate internally in the $m = 0$ azimuthal swirl mode while remaining circular and shape-stable**, while wider droplets ($R > R_{\mathrm{shape}}(H)$) develop growing $m = 2, 3, \dots$ interfacial undulations.

3. **Resolution convergence and robustness (Suite 8)**: At the canonical interior point $(R, H) = (4\ell, 4\ell)$ ($\alpha = 2.5, \Gamma = 2.0$, free plates), refining $N = 6 \to 8 \to 10$ confirms $\alpha_c^{\mathrm{swirl}} = 1.89201 \to 1.89269 \to 1.89291 < 2.5$ (unstable swirl) while $\mathrm{Re}\,\sigma_{m=2} < 0$ across all three interface models ($\mathrm{N}: -0.0218$, $\mathrm{P}: -0.4343$, $\mathrm{S}: -0.2573$). Conversely, inside the low-$\Gamma$ Hopf shape-first lobe $(R, H) = (1.5\ell, 25\ell)$ ($\alpha = 2.5, \Gamma = 0.5$), Models N and P converge to $\sigma_{m=2} = +0.01606 \pm 0.33815i$ and $+0.01615 \pm 0.33815i$ at $N = 10$ while $m = 0$ swirl is strictly stable ($R = 1.5 < R_{\mathrm{swirl}}^{\mathrm{2D}} = 2.494$).

---

## 5. Verified Sources Used

1. B. C. Sessa, F. Cao, R. A. Pelcovits, T. R. Powers, and G. Duclos, *Interfacial instability of confined three-dimensional active droplets*, Phys. Rev. Research **8**, 013120 (2026), `https://doi.org/10.1103/ytwv-7swk` (`https://arxiv.org/abs/2506.17532`).
2. M. R. Nejad and J. M. Yeomans, *Spontaneous rotation of active droplets in two and three dimensions*, PRX Life **1**, 023008 (2023), `https://doi.org/10.1103/PRXLife.1.023008` (`https://arxiv.org/abs/2305.04018`).
3. M. Varghese, A. Baskaran, M. F. Hagan, and A. Baskaran, *Confinement-induced self-pumping in 3D active fluids*, Phys. Rev. Lett. **125**, 268003 (2020), `https://arxiv.org/abs/2007.09277`.
4. H. Soni, W. Luo, R. A. Pelcovits, and T. R. Powers, *Stability of the interface of an isotropic active fluid*, Soft Matter **15**, 6318–6330 (2019), `https://arxiv.org/abs/1904.01558`.

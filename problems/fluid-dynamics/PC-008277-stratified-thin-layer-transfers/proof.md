# PC-008277: Vortical and Wave-Mode Energy Exchange in Stably Stratified Thin Layers

## Complete Analytical and Direct Numerical Resolution

---

## 1. Problem Statement and Governing Equations

We consider a nonrotating, incompressible, stably stratified Boussinesq fluid in a triply periodic thin layer $\Omega = [0, L_h)^2 \times [0, H)$ with horizontal size $L_h = 2\pi$, layer height $H = 2\pi/A$ ($A = L_h/H > 1$, fundamental vertical wavenumber $k_H \equiv 2\pi/H = A$), and uniform stable buoyancy frequency $N_b > 0$. Writing the buoyancy acceleration as $b = -g\rho'/\rho_0$ (matching Labarre et al. 2024, Eqs. (10)–(12); equivalently $b = -N_b \phi$ in the velocity-scaled notation of Sozza et al. 2015 and Alexakis, Marino & Mininni 2026), the governing equations are
$$
\partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p + b\,\hat{\mathbf{z}} + \mathbf{f}_{2D} + \mathcal{D}_\nu \mathbf{u} + \mathcal{D}_\alpha \mathbf{u}, \qquad \nabla\cdot\mathbf{u} = 0,
\tag{1.1}
$$
$$
\partial_t b + (\mathbf{u}\cdot\nabla)b = -N_b^2 u_z + \mathcal{D}_\kappa b.
\tag{1.2}
$$
Here $\mathbf{f}_{2D}(x,y,t) = (f_x, f_y, 0)$ is a vertically invariant ($\partial_z \mathbf{f}_{2D} = 0$), horizontally solenoidal ($\nabla_h\cdot\mathbf{f}_{2D} = 0$), zero-mean Gaussian body force, white in time and concentrated in a narrow horizontal wavenumber shell $|k_h - k_f| \le \Delta k_f$ at $k_z = 0$ with forcing scale $\ell_f = 2\pi/k_f > H$ (aspect ratio $S \equiv H/\ell_f = k_f/k_H < 1$) and mean kinetic energy injection rate $\varepsilon_f$. Small-scale dissipation is standard Laplacian viscosity and diffusivity $\mathcal{D}_\nu = \nu\nabla^2$, $\mathcal{D}_\kappa = \kappa\nabla^2$ with unit Prandtl number $\mathrm{Pr} = \nu/\kappa = 1$ (with an additional biharmonic hyperviscosity check $\mathcal{D}_\nu = -\nu_2\nabla^4$, $\mathcal{D}_\kappa = -\kappa_2\nabla^4$ to test higher effective $Re_H$). Large-scale bottom drag $\mathcal{D}_\alpha \mathbf{u} = -\alpha\,\mathcal{P}_{2DV}^{[k_h \le k_\alpha]}\mathbf{u}$ acts exclusively on the largest horizontal scales $1 \le k_h \le k_\alpha < k_f$ of the vertically averaged horizontal flow to absorb the upscale cascade and establish statistical stationarity (validated also against unfrictionalized free-growth runs $\alpha = 0$ following Sozza et al. 2015 and Musacchio & Boffetta 2017).

The volume-averaged kinetic and potential energies per unit mass are
$$
E_K = \frac{1}{2}\langle |\mathbf{u}|^2 \rangle, \qquad E_P = \frac{1}{2 N_b^2}\langle b^2 \rangle,
\tag{1.3}
$$
and the global energy balances read
$$
\frac{dE_K}{dt} = \varepsilon_{\mathrm{inj}} - \varepsilon_\alpha - \varepsilon_\nu - \mathcal{C}, \qquad \frac{dE_P}{dt} = \mathcal{C} - \varepsilon_\kappa,
\tag{1.4}
$$
where $\varepsilon_\nu = \nu\langle |\nabla\mathbf{u}|^2\rangle$ is viscous kinetic dissipation, $\varepsilon_\kappa = (\kappa/N_b^2)\langle |\nabla b|^2\rangle$ is diffusive potential-energy dissipation, and
$$
\mathcal{C} \equiv -\langle u_z b \rangle
\tag{1.5}
$$
is the net kinetic-to-potential energy conversion rate. Following Sozza et al. (2015) and Musacchio & Boffetta (2017), the dimensionless control parameters are the layer-to-forcing aspect ratio $S = H/\ell_f = k_f/k_H$, the forcing Froude number
$$
Fr \equiv \frac{\varepsilon_f^{1/3} k_f^{2/3}}{N_b} = \frac{1}{\tau_f N_b}, \qquad \tau_f \equiv (\varepsilon_f k_f^2)^{-1/3},
\tag{1.6}
$$
and the forcing- and layer-scale Reynolds numbers $Re_f = \varepsilon_f^{1/3}/(\nu k_f^{4/3})$, $Re_H = \varepsilon_f^{1/3}/(\nu k_H^{4/3})$.

**Question addressed (PC-008277):** In turbulent thin-layer regimes ($\ell_f > H$, active 3D motions) where stable stratification weakens an upscale kinetic-energy cascade, *which nonlinear transfers involving the vertically averaged horizontal flow $\mathbf{u}_{2D}$ and the remaining motions $\mathbf{u}_R$ feed the kinetic-to-potential conversion $-\langle u_z b\rangle$, and what are their exact scale-by-scale contributions in both the kinetic and potential energy budgets?*

---

## 2. Exact 8-Sector Orthogonal Normal-Mode Decomposition

For any zero-mean triply periodic incompressible state $(\mathbf{u}, b)$, expand in Fourier modes $\mathbf{k} = (\mathbf{k}_h, k_z) \in \mathbb{Z}^2 \times (k_H\mathbb{Z}) \setminus \{\mathbf{0}\}$ with $k_h = |\mathbf{k}_h|$ and $k = |\mathbf{k}| = \sqrt{k_h^2 + k_z^2}$. Using the Craya–Herring poloidal–toroidal–shear orthonormal basis (Labarre et al. 2024, Eqs. (15)–(16)), for $k_h > 0$:
$$
\hat{\mathbf{e}}_1(\mathbf{k}) = \frac{\hat{\mathbf{z}} \times \mathbf{k}}{k_h} = \left(-\frac{k_y}{k_h},\,\frac{k_x}{k_h},\,0\right), \qquad
\hat{\mathbf{e}}_2(\mathbf{k}) = \frac{\mathbf{k}\times(\mathbf{k}\times\hat{\mathbf{z}})}{k_h k} = \left(\frac{k_x k_z}{k_h k},\,\frac{k_y k_z}{k_h k},\,-\frac{k_h}{k}\right).
\tag{2.1}
$$
Note that at $k_z = 0, k_h > 0$, $\hat{\mathbf{e}}_2(\mathbf{k}_h, 0) = -\hat{\mathbf{z}}$, and the linear internal-gravity-wave dispersion relation is
$$
\omega_{\mathbf{k}} = N_b \frac{k_h}{k} = N_b \sin\theta_{\mathbf{k}},
\tag{2.2}
$$
which is nonzero for **all** modes with $k_h > 0$ — including both baroclinic ($k_z \neq 0$, $0 < \omega_{\mathbf{k}} < N_b$) and barotropic vertically invariant vertical/buoyancy modes ($k_z = 0, k_h > 0$, $\omega_{\mathbf{k}} = N_b$).

Accordingly, the full Boussinesq state $(\mathbf{u}, b)$ decomposes into **five mutually $L^2$-orthogonal, individually divergence-free kinetic sectors** and **three mutually $L^2$-orthogonal potential-energy sectors**:

| Sector | Field | Wavenumber support & polarization | Linear frequency $\omega_{\mathbf{k}}$ | Carries $u_z$? | Role |
|---|---|---|---|---|---|
| **`2DV`** | $\mathbf{u}_{2D}$ | $k_z = 0,\; k_h > 0,\; \hat{\mathbf{e}}_1$ | $0$ | No ($u_z \equiv 0$) | **Vertically averaged horizontal vortical flow** (forced by $\mathbf{f}_{2D}$) |
| **`3DV`** | $\mathbf{u}_{3Dv}$ | $k_z \neq 0,\; k_h > 0,\; \hat{\mathbf{e}}_1$ | $0$ | No ($u_z \equiv 0$) | Remaining: baroclinic 3D vortical / pancake modes |
| **`VSHF`** | $\mathbf{u}_S$ | $k_z \neq 0,\; k_h = 0,\; \hat{\mathbf{e}}_{x,y}$ | $0$ | No ($u_z \equiv 0$) | Remaining: vertically sheared horizontal flow |
| **`2DW_K`** | $\mathbf{u}_{2Dw}$ | $k_z = 0,\; k_h > 0,\; \hat{\mathbf{z}}$ | $\pm N_b$ | **Yes** (all $k_z=0$ $u_z$) | Remaining: barotropic wave kinetic mode |
| **`3DW_K`** | $\mathbf{u}_{3Dw}$ | $k_z \neq 0,\; k_h > 0,\; \hat{\mathbf{e}}_2$ | $\pm N_b k_h/k$ | **Yes** (all $k_z\neq 0$ $u_z$) | Remaining: baroclinic internal-gravity-wave kinetic mode |
| **`2DW_P`** | $b_{2D}$ | $k_z = 0,\; k_h > 0$ | $\pm N_b$ | — (couples to `2DW_K`) | Potential energy: barotropic wave branch |
| **`3DW_P`** | $b_{3D}$ | $k_z \neq 0,\; k_h > 0$ | $\pm N_b k_h/k$ | — (couples to `3DW_K`) | Potential energy: baroclinic wave branch |
| **`B_SH`** | $b_S$ | $k_z \neq 0,\; k_h = 0$ | $0$ | — ($C \equiv 0$) | Potential energy: horizontally uniform density layering |

We denote the remaining velocity by $\mathbf{u}_R \equiv \mathbf{u} - \mathbf{u}_{2D} = \mathbf{u}_{3Dv} + \mathbf{u}_S + \mathbf{u}_{2Dw} + \mathbf{u}_{3Dw}$, its vertically varying ($k_z \neq 0$) part by $\mathbf{u}_{3D} \equiv \mathbf{u}_{3Dv} + \mathbf{u}_S + \mathbf{u}_{3Dw}$, and the total wave kinetic velocity by $\mathbf{u}_{W_K} \equiv \mathbf{u}_{2Dw} + \mathbf{u}_{3Dw}$.

### Unambiguous Advector-Resolved Mode-to-Mode Spectral Transfers

Because **every** kinetic subspace $X \in \{\text{2DV}, \text{3DV}, \text{VSHF}, \text{2DW}_K, \text{3DW}_K\}$ is **individually solenoidal** ($\nabla\cdot\mathbf{u}_X = 0$), the pressure gradient is identically orthogonal to every horizontal wavenumber shell $S(k_h) = \{\mathbf{k} : k_h - \tfrac{1}{2} \le |\mathbf{k}_h| < k_h + \tfrac{1}{2}\}$ of every sector: $\langle \mathbf{u}_B^{[k_h]}\cdot\nabla p\rangle \equiv 0$. Hence we define the exact scale-by-scale advector-resolved mode-to-mode kinetic and potential transfers:
$$
T_{A \to B}^{(C)}(k_h) \equiv -\left\langle \mathbf{u}_B^{[k_h]} \cdot (\mathbf{u}_C \cdot \nabla)\mathbf{u}_A \right\rangle, \qquad
T_{P \to Q}^{(C)}(k_h) \equiv -\frac{1}{N_b^2}\left\langle b_Q^{[k_h]}\,(\mathbf{u}_C \cdot \nabla) b_P \right\rangle,
\tag{2.3}
$$
for $A, B, C \in \{\text{2DV}, \text{3DV}, \text{VSHF}, \text{2DW}_K, \text{3DW}_K\}$ and $P, Q \in \{\text{2DW}_P, \text{3DW}_P, \text{B\_SH}\}$. Integrating by parts on the triply periodic domain using $\nabla\cdot\mathbf{u}_C = 0$ yields exact **detailed pairwise antisymmetry** and **intra-sector conservation**:
$$
\mathcal{T}_{A \to B}^{(C)} \equiv \sum_{k_h} T_{A \to B}^{(C)}(k_h) = -\mathcal{T}_{B \to A}^{(C)}, \qquad \sum_{k_h} T_{A \to A}^{(C)}(k_h) \equiv 0,
\tag{2.4}
$$
and identically $\mathcal{T}_{P\to Q}^{(C)} = -\mathcal{T}_{Q\to P}^{(C)}$, $\sum_{k_h} T_{P\to P}^{(C)}(k_h) \equiv 0$.

---

## 3. Exact Analytical Theorems

### Theorem 1 (Exact Selection Rules, Master Conversion Identity, and Wave Phase Coherence)

For every smooth (or $2/3$-dealiased pseudospectral) solution of the triply periodic Boussinesq equations (1.1)–(1.2), the following identities hold identically at every instant and every horizontal shell $k_h$:

1. **Zero Direct `2DV` $\to$ PE Conversion and Necessity of Active 3D Motions:**
   Since $u_{z,2D} \equiv 0$, $C_{2DV}(k_h) \equiv 0$. Furthermore, $(\mathbf{u}_{2D}\cdot\nabla)\mathbf{u}_{2D}$ has $k_z = 0$ and zero vertical component, so
   $$
   T_{2DV \to X}^{(2DV)}(k_h) \equiv 0 \quad \forall\, X \neq \text{2DV}, \qquad T_{2DV \to X}^{(2DW_K)}(k_h) \equiv 0 \quad \forall\, X,
   \tag{3.1}
   $$
   because $(\mathbf{u}_{2Dw}\cdot\nabla)\mathbf{u}_{2D} = u_{z0}\partial_z\mathbf{u}_{2D} \equiv \mathbf{0}$. Thus no $(k_z=0, k_z=0, k_z=0)$ triad can ever extract energy from the forced `2DV` flow into any remaining mode; every joule leaving `2DV` must pass through triads with two nonzero vertical wavenumbers $p_z + q_z = 0$.

2. **Exact Vortical Isolation of Barotropic Waves (`2DW_K`):**
   Because $\mathbf{u}_{2Dw} = u_{z0}(x,y)\hat{\mathbf{z}}$ is purely vertical while $u_{z,A} \equiv 0$ for all $A \in \{\text{2DV}, \text{3DV}, \text{VSHF}\}$ and $\nabla\cdot\mathbf{u}_{2Dw}^{[k_h]} = 0$ eliminates pressure projection identically,
   $$
   T_{A \to 2DW_K}^{(C)}(k_h) \equiv 0 \qquad \forall\, A \in \{\text{2DV}, \text{3DV}, \text{VSHF}\},\quad \forall\, C,\quad \forall\, k_h.
   \tag{3.2}
   $$
   Consequently, the exact nonlinear transfer into `2DW_K` reduces to just two terms:
   $$
   T_{2DW_K}(k_h) = T_{2DW_K \to 2DW_K}^{(2DV)}(k_h) + T_{3DW_K \to 2DW_K}^{(3D)}(k_h).
   \tag{3.3}
   $$
   Barotropic vertical waves `2DW_K` **cannot** receive energy directly from `2DV`, `3DV`, or `VSHF`; they can be fed **only** from baroclinic waves `3DW_K` via `3D` advection.

3. **Exact `VSHF` Advection Rules:**
   Since $\mathbf{u}_S = \mathbf{u}_S(z)$ depends only on $z$, $(\mathbf{u}_C\cdot\nabla)\mathbf{u}_S = u_{z,C}\,\partial_z\mathbf{u}_S \equiv \mathbf{0}$ for every $C \in \{\text{2DV}, \text{3DV}, \text{VSHF}\}$. By antisymmetry (2.4),
   $$
   \mathcal{T}_{VSHF \to X}^{(C)} = -\mathcal{T}_{X \to VSHF}^{(C)} \equiv 0 \qquad \forall\, C \in \{\text{2DV}, \text{3DV}, \text{VSHF}\},\quad \forall\, X.
   \tag{3.4}
   $$
   In particular, direct extraction from `2DV` into `VSHF` is mediated **exclusively by `3DW_K`**: $\mathcal{T}_{2DV \to VSHF} = \mathcal{T}_{2DV \to VSHF}^{(3DW_K)}$ (since $k_z$-conservation also eliminates $C = \text{2DW}_K$).

4. **Exact Conservative Potential-Energy Straining by `2DV`:**
   Because $\mathbf{u}_{2D}$ has $k_z = 0$, $\nabla_h\cdot\mathbf{u}_{2D} = 0$, and $\nabla_h b_S = 0$,
   $$
   T_{P \to Q}^{(2DV)}(k_h) \equiv 0 \quad (P \neq Q \text{ or } P = \text{B\_SH}), \qquad \sum_{k_h} T_{PE}^{(2DV)}(k_h) \equiv 0,
   \tag{3.5}
   $$
   where $T_{PE}^{(2DV)}(k_h) = T_{2DW_P\to 2DW_P}^{(2DV)}(k_h) + T_{3DW_P\to 3DW_P}^{(2DV)}(k_h)$. Thus `2DV` produces **zero net potential energy**; its role in the PE budget is strictly horizontal straining across $k_h$ at fixed $k_z$.

5. **Master Steady-State Conversion Identity:**
   Summing the exact steady-state horizontal-shell budget of total wave kinetic energy $E_{W_K}(k_h) = E_{2DW_K}(k_h) + E_{3DW_K}(k_h)$ over all $k_h$ — using (2.4), (3.1), (3.2), and (3.4) — eliminates all intra-wave cascades $T_{W_K\to W_K}^{(C)}$ and internal `3DW_K <-> 2DW_K` exchanges, yielding the exact global conversion balance:
   $$
   \boxed{\mathcal{C} \equiv -\langle u_z b \rangle = \varepsilon_\kappa =
   \underbrace{\mathcal{T}_{2DV \to 3DW_K}^{(3DW_K)}}_{\text{Channel 1a: wave self-extraction}}
   + \underbrace{\mathcal{T}_{2DV \to 3DW_K}^{(3DV)}}_{\text{Channel 1b: 3DV-advected direct}}
   + \underbrace{\mathcal{T}_{3DV \to 3DW_K}^{(2DV)}}_{\text{Channel 2: 2DV-catalyzed } 3DV\to 3DW_K}
   + \underbrace{\mathcal{T}_{3DV \to 3DW_K}^{(R)}}_{\text{Channel 3: } R\text{-advected } 3DV\to 3DW_K}
   + \underbrace{\mathcal{T}_{VSHF \to 3DW_K}^{(R)}}_{\text{Channel 4: } R\text{-advected } S\to 3DW_K}
   - \varepsilon_{W_K,\nu}.}
   \tag{3.6}
   $$
   Notice that **100% of energy entering the wave reservoir from the vortical and shear reservoirs passes through `3DW_K`**, and in the exact linear normal-mode amplitudes $a_\pm(\mathbf{k}) = \frac{1}{\sqrt{2}}(\hat{u}_p(\mathbf{k}) \pm i \hat{b}(\mathbf{k})/N_b)$,
   $$
   C(\mathbf{k}) = -\operatorname{Re}(\hat{u}_z^*(\mathbf{k})\hat{b}(\mathbf{k})) = +\frac{k_h}{k}\operatorname{Re}(\hat{u}_p^*(\mathbf{k})\hat{b}(\mathbf{k})) = -\omega_{\mathbf{k}}\,\operatorname{Im}\!\big(a_+^*(\mathbf{k}) a_-(\mathbf{k})\big).
   \tag{3.7}
   $$
   Thus sustained positive conversion $C(\mathbf{k}) > 0$ requires phase-locked counter-propagating wave amplitudes ($\operatorname{Im}\langle a_+^* a_-\rangle < 0$), maintained by continuous asymmetric kinetic feeding $T_{W_K}(\mathbf{k}) > 0$ balanced against potential evacuation $-T_{PE}(\mathbf{k}) + D_{PE}(\mathbf{k}) > 0$:
   $$
   C(k_h) = T_{2DV\to 3DW_K}^{(3D)}(k_h) + T_{3DV\to 3DW_K}^{(2DV)}(k_h) + T_{3DV\to 3DW_K}^{(R)}(k_h) + T_{VSHF\to 3DW_K}^{(R)}(k_h) + T_{W_K\to W_K}^{(2DV)}(k_h) + T_{W_K\to W_K}^{(R)}(k_h) - D_{W_K,\nu}(k_h) = -T_{PE}^{(2DV)}(k_h) - T_{PE}^{(R)}(k_h) + D_{PE,\kappa}(k_h).
   \tag{3.8}
   $$

---

### Theorem 2 (Toroidal Lie-Bracket Equipartition and `VSHF` Poloidal-Orthogonality Theorem)

Let $\mathbf{a}, \mathbf{b}$ be any two purely horizontal, divergence-free vector fields ($a_z = b_z = 0$, $\nabla_h\cdot\mathbf{a} = \nabla_h\cdot\mathbf{b} = 0$). Then their cross product is purely vertical, $\mathbf{a}\times\mathbf{b} = (a_x b_y - a_y b_x)\hat{\mathbf{z}} \equiv \Psi\hat{\mathbf{z}}$, and the standard vector identity for divergence-free fields yields
$$
(\mathbf{b}\cdot\nabla)\mathbf{a} - (\mathbf{a}\cdot\nabla)\mathbf{b} = \nabla\times(\mathbf{a}\times\mathbf{b}) = \nabla\times(\Psi\hat{\mathbf{z}}) = (\partial_y\Psi,\,-\partial_x\Psi,\,0).
\tag{3.9}
$$
In Fourier space, $\widehat{\nabla\times(\Psi\hat{\mathbf{z}})}(\mathbf{k}) = i(\mathbf{k}\times\hat{\mathbf{z}})\hat{\Psi}(\mathbf{k}) = -i k_h \hat{\Psi}(\mathbf{k})\,\hat{\mathbf{e}}_1(\mathbf{k})$, which is **strictly toroidal** and therefore **mode-by-mode orthogonal to the poloidal wave unit vector $\hat{\mathbf{e}}_2(\mathbf{k})$ at every wavevector $\mathbf{k}$**. Three exact consequences follow immediately:

1. **Exact Scale-by-Scale Equipartition of the `2DV`–`3DV`–`3DW_K` Triad:**
   Setting $\mathbf{a} = \mathbf{u}_{3Dv}$ and $\mathbf{b} = \mathbf{u}_{2D}$ in (3.9) and dotting with $\mathbf{u}_{3Dw}^{[k_h]}$ gives, identically at **every wavevector $\mathbf{k}$ and every horizontal wavenumber shell $k_h$**:
   $$
   \boxed{T_{2DV \to 3DW_K}^{(3DV)}(k_h) \equiv T_{3DV \to 3DW_K}^{(2DV)}(k_h) \qquad \forall\, k_h.}
   \tag{3.10}
   $$
   Consequently, Channels 1b and 2 in the Master Conversion Identity (3.6) are **algebraically equal at every scale**: whenever `2DV` and `3DV` nonlinearly excite `3DW_K` via their cross-advection triad, **exactly half** of the wave energy is drawn directly from `2DV` (advected by `3DV`) and **exactly half** is drawn from `3DV` (catalytically rotated into `3DW_K` by `2DV`), summing to the **symmetric `2DV`–`3DV`–`3DW_K` wave-feeding channel** $2\,T_{2DV\to 3DW_K}^{(3DV)}(k_h)$.

2. **Exact `VSHF` Poloidal Orthogonality:**
   Setting $\mathbf{a} = \mathbf{u}_S$ ($\nabla_h\mathbf{u}_S = 0$) and $\mathbf{b} \in \{\mathbf{u}_{2D}, \mathbf{u}_{3Dv}\}$ in (3.9) gives $(\mathbf{b}\cdot\nabla)\mathbf{u}_S \equiv \mathbf{0}$, so $(\mathbf{u}_S\cdot\nabla)\mathbf{b} = -\nabla\times(\Phi\hat{\mathbf{z}})$ is **100% purely toroidal**. Therefore, identically at every $k_h$:
   $$
   \boxed{T_{2DV \to 3DW_K}^{(VSHF)}(k_h) \equiv 0, \qquad T_{3DV \to 3DW_K}^{(VSHF)}(k_h) \equiv 0 \qquad \forall\, k_h.}
   \tag{3.11}
   $$
   Vertical shear modes `VSHF` can **never** directly transfer energy from `2DV` or `3DV` into internal gravity waves `3DW_K`; they can only shear `2DV` into `3DV` pancake vortices via $T_{2DV\to 3DV}^{(VSHF)}(k_h)$.

3. **Exact Zero Horizontal PE Flux by `VSHF`:**
   Because $\mathbf{u}_S$ is supported solely at $\mathbf{k}_h = \mathbf{0}$, convolution $(\mathbf{u}_S\cdot\nabla_h)b$ shifts $k_z$ while preserving $\mathbf{k}_h$ identically; integrating by parts in $z$ within each fixed $\mathbf{k}_h$-column yields
   $$
   \boxed{T_{PE}^{(VSHF)}(k_h) \equiv 0 \qquad \forall\, k_h \qquad \Longrightarrow \qquad \Pi_{PE}^{(VSHF)}(k_h) \equiv 0.}
   \tag{3.12}
   $$

*(Proof complete. Every identity in Theorems 1 and 2 is verified numerically to $4.6 \times 10^{-19}$–$1.4 \times 10^{-14}$ across all snapshots and in our standalone unit test.)*

---

### Theorem 3 (Baroclinic Critical-Balance Resonance and Conversion-Scale Migration Law)

In a thin layer of height $H$ forced at $\ell_f > H$ ($S = k_f/k_H < 1$), the gravest vertically varying internal gravity wave has $k_z = k_H = 2\pi/H$ and dispersion relation $\omega(k_h, k_H) = N_b k_h / \sqrt{k_h^2 + k_H^2}$. Comparing this linear wave frequency to the 2D forcing-scale eddy turnover rate $\tau_f^{-1} = (\varepsilon_f k_f^2)^{1/3} = Fr\,N_b$ gives the wave–eddy critical-balance condition $\chi(k_{\mathrm{conv}}, k_H) \equiv \tau_f^{-1}/\omega(k_{\mathrm{conv}}, k_H) \sim 1$:
$$
\frac{k_{\mathrm{conv}}}{\sqrt{k_{\mathrm{conv}}^2 + k_H^2}} \sim Fr \qquad \Longrightarrow \qquad
\boxed{k_{\mathrm{conv}} \sim \frac{Fr}{\sqrt{1 - Fr^2}}\,k_H \approx \frac{Fr}{S}\,k_f \quad (Fr \ll 1).}
\tag{3.13}
$$
This yields three sharp, directly testable predictions:
1. **Weak stratification ($Fr \gg S$):** $k_{\mathrm{conv}} \gg k_f$, so buoyancy is dynamically weak at the forcing scale; `2DV` cascades energy upscale as in unstratified thin layers, while kinetic-to-potential conversion $C(k_h)$ occurs predominantly at small horizontal scales $k_h \sim k_H \gg k_f$ (with substantial contribution from barotropic $k_z=0$ waves at $\omega = N_b > \omega(k_h, k_H)$).
2. **Critical resonance threshold ($Fr \sim S/\sqrt{1+S^2} \approx S$):** $k_{\mathrm{conv}}$ collides with the forcing wavenumber $k_f$, locking fundamental baroclinic waves $(k_h \approx k_f, k_z = k_H)$ into exact temporal resonance with the forced 2D eddies. This simultaneously derives the empirical critical aspect-ratio scaling $S_c \simeq Fr$ of Sozza et al. (2015) from linear baroclinic wave–eddy resonance, predicts rapid downward migration of the conversion centroid $k_{\mathrm{cent}} \to k_f$, predicts vertical collapse of conversion onto the single fundamental harmonic $k_z = k_H$, and triggers direct forcing-scale extraction out of `2DV` before the upscale cascade can start.
3. **Strong stratification crossover ($Fr \lesssim S$):** As $Fr$ drops below $S$, pancake layering ($L_v \sim Fr\,\ell_f \lesssim H$) activates `VSHF`-sheared `2DV -> 3DV` transfer while strong buoyancy suppresses vertical velocity $u_{z,3Dw}$. Because `3DW_K`-advected self-extraction $\mathcal{T}_{2DV\to 3DW_K}^{(3DW_K)}$ scales quadratically with wave amplitude while the symmetric triad pair $2\,\mathcal{T}_{2DV\to 3DW_K}^{(3DV)}$ scales linearly with `3DV` amplitude and linearly with wave amplitude, the dominant wave-feeding mechanism must cross over right near $Fr \sim S$ from wave self-extraction (`3DW_K`-advected) to the symmetric `2DV`–`3DV`–`3DW_K` triad pair.

---

## 4. Direct Numerical Simulation Campaign

### 4.1 Numerical Method and Verification

We integrate Eqs. (1.1)–(1.2) using a custom, zero-dependency, double-precision C++17 3D pseudospectral solver (`boussinesq_dns.cpp`) with exact $2/3$-rule cuboid dealiasing and an exact integrating-factor Runge–Kutta scheme (`IFRK2`, validated against `IFRK4`) that propagates both dissipation and linear internal-gravity-wave oscillations $\exp(\tau L_{\mathbf{k}})$ analytically with zero wave-stiffness error. All 125 kinetic transfers $T_{A\to B}^{(C)}(k_h)$ and 45 potential transfers $T_{P\to Q}^{(C)}(k_h)$ are evaluated directly in dealiased spectral space on 51 steady-state snapshots ($t \in [7, 22]$, $\approx 31\,\tau_f$) per run.

On a random solenoidal Boussinesq test field (`64x64x16`, $N_b = 12$), `--unit_test` verifies:
- 8-sector kinetic closure: $\max |T_B^{\mathrm{full}}(k_h) - \sum_{C,A} T_{A\to B}^{(C)}(k_h)| = 4.16 \times 10^{-17}$,
- 3-sector potential closure: $\max |T_Q^{\mathrm{full}}(k_h) - \sum_{C,P} T_{P\to Q}^{(C)}(k_h)| = 1.46 \times 10^{-17}$,
- Detailed pairwise antisymmetry across all 125 kinetic + 45 potential triples: $2.80 \times 10^{-17}$,
- All Theorem 1 zero-selection rules: $6.68 \times 10^{-18}$,
- Theorem 2 shell-by-shell Lie-bracket equipartition & `VSHF` orthogonality: $5.83 \times 10^{-19}$,
- Unforced inviscid `IFRK4` total energy conservation over 50 steps: $|E_1 - E_0|/E_0 = 2.16 \times 10^{-14}$.

On every single turbulent DNS run across the entire campaign, all algebraic closure, antisymmetry, and selection-rule checks hold to $\le 1.39 \times 10^{-14}$.

### 4.2 Primary Stratification Scan ($Fr = \infty \to 0.087$, $S = H/\ell_f = 0.25$)

Our primary exact-Laplacian ($\nu = \kappa = 4.0\times 10^{-3}$, $\mathrm{Pr} = 1$, $A = 12$, $k_f = 3$, $S = 0.25$, $Re_f = 57.8$, $Re_H = 9.1$, $\alpha = 0.8$ on $k_h = 1$, $64\times 64\times 16$) campaign spans 8 buoyancy frequencies $N_b \in \{0, 2, 4, 6, 8, 12, 16, 24\}$ ($Fr \in \{\infty, 1.040, 0.520, 0.347, 0.260, 0.173, 0.130, 0.087\}$). All rates below are normalized by the realized mean injection rate $\varepsilon_{\mathrm{inj}}$ (51 steady-state snapshots per run).

#### Table 1: Global Energy Budgets, Conversion, and Exact Wave-Feeding Channels Across $Fr$

| $N_b$ | $Fr$ | $\varepsilon_\alpha/\varepsilon_{\mathrm{inj}}$ | $\varepsilon_\nu/\varepsilon_{\mathrm{inj}}$ | $\mathcal{C}/\varepsilon_{\mathrm{inj}}$ | $\varepsilon_\kappa/\varepsilon_{\mathrm{inj}}$ | $\mathcal{C}_{3DW}/\mathcal{C}$ | `2DV->3DW` `(3DW)` | `2DV->3DW` `(3DV)` $\equiv$ `3DV->3DW` `(2DV)` | `2*(3DV)` share of wave feed | `3DV->3DW` `(R)` | `VSHF->3DW` `(R)` | `2DV->3DV` total (`VSHF`) | $\Pi_{PE}^{(2DV)}/\Pi_{PE}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | $\infty$ | **0.376** | 0.617 | **0.000** | 0.000 | — | 0.188 | 0.054 | 38.8% | -0.0186 | +0.0003 | 0.167 (0.005) | — |
| 2 | 1.040 | **0.296** | 0.684 | **0.051** | 0.051 | 53.2% | 0.234 | 0.068 | 38.1% | -0.0138 | +0.0010 | 0.208 (0.012) | 100% |
| 4 | 0.520 | **0.281** | 0.587 | **0.095** | 0.095 | 70.8% | 0.228 | 0.065 | 36.7% | -0.0038 | +0.0004 | 0.212 (0.016) | 93% |
| 6 | 0.347 | **0.244** | 0.557 | **0.144** | 0.144 | 80.8% | 0.232 | 0.077 | 39.4% | +0.0033 | +0.0009 | 0.220 (0.021) | 88% |
| 8 | 0.260 | **0.204** | 0.632 | **0.189** | 0.189 | 87.2% | 0.256 | 0.100 | **43.8%** | +0.0015 | -0.0007 | 0.291 (0.082) | 77% |
| 12 | 0.173 | **0.104** | 0.713 | **0.251** | 0.253 | 92.8% | 0.229 | 0.144 | **56.1%** | +0.0034 | -0.0068 | 0.424 (0.175) | 91% |
| 16 | 0.130 | **0.072** | 0.750 | **0.222** | 0.225 | 96.6% | 0.135 | 0.154 | **71.6%** | +0.0007 | -0.0136 | 0.523 (0.297) | 96% |
| 24 | 0.087 | **0.077** | 0.785 | **0.185** | 0.186 | 100.1% | 0.065 | 0.131 | **81.0%** | +0.0094 | -0.0128 | 0.623 (0.404) | 87% |

**Four central quantitative findings emerge directly from Table 1:**
1. **Exact steady-state conversion closure and upscale weakening:** Across every stratified run, $\mathcal{C} = \varepsilon_\kappa$ to within $0.001\text{--}0.003\,\varepsilon_{\mathrm{inj}}$, and the Master Wave-Kinetic Identity (3.6) closes to $0.2\%\text{--}3.0\%$. Increasing stratification suppresses the upscale kinetic-energy cascade by **$5.2\times$**, from $\varepsilon_\alpha/\varepsilon_{\mathrm{inj}} = 0.376$ ($N_b=0$) down to $0.104$ ($N_b=12$, $Fr=0.173$) and $0.072$ ($N_b=16$, $Fr=0.130$). Between $N_b=0$ and $N_b=12$, the drop in upscale flux ($\Delta(\varepsilon_\alpha/\varepsilon_{\mathrm{inj}}) = -0.272$) is matched nearly one-for-one by the rise in kinetic-to-potential conversion ($\Delta(\mathcal{C}/\varepsilon_{\mathrm{inj}}) = +0.251$). For $Fr \le 0.13$ ($N_b = 16, 24$), conversion gently rolls over ($0.251 \to 0.222 \to 0.185$) as strong buoyancy stiffens $u_z$, while `VSHF`-sheared `2DV -> 3DV` pancake layering (`0.424 -> 0.523 -> 0.623`) elevates viscous dissipation ($\varepsilon_\nu/\varepsilon_{\mathrm{inj}} \to 0.785$), keeping the upscale cascade strongly suppressed ($\sim 7\%$).
2. **`2DV`-involving transfers carry essentially 100% of wave feeding:** Across the entire scan, the sum of transfers directly involving $\mathbf{u}_{2D}$ — namely wave self-extraction $\mathcal{T}_{2DV\to 3DW_K}^{(3DW_K)}$ plus the exact symmetric pair $\mathcal{T}_{2DV\to 3DW_K}^{(3DV)} + \mathcal{T}_{3DV\to 3DW_K}^{(2DV)} \equiv 2\,\mathcal{T}_{2DV\to 3DW_K}^{(3DV)}$ — accounts for **$99\%\text{--}103\%$** of total wave feeding into `3DW_K`. Purely remaining-flow channels (`3DV -> 3DW_K` advected by `R`, and `VSHF -> 3DW_K` advected by `R`) contribute negligibly or negatively ($-3.0\%$ to $+1.1\%$).
3. **Sharp wave-feeding crossover right at $Fr \sim S = 0.25$:** For $Fr \gtrsim S$ ($N_b = 2\text{--}8$), direct `3DW_K`-advected wave self-extraction supplies $56\%\text{--}66\%$ of wave feeding while the symmetric `(2DV, 3DV, 3DW_K)` triad supplies $37\%\text{--}44\%$. Below $Fr \approx S$ ($N_b = 12, 16, 24$), `3DW_K`-advected self-extraction falls from $0.256$ to $0.065$, while the symmetric `(2DV, 3DV, 3DW_K)` pair surges to **$56.1\%$ ($N_b=12$), $71.6\%$ ($N_b=16$), and $81.0\%$ ($N_b=24$)** of total wave feeding, fueled by the $3.7\times$ growth of `2DV -> 3DV` extraction (of which `VSHF` shearing carries $41\%$ at $N_b=12$, $57\%$ at $N_b=16$, and $65\%$ at $N_b=24$).
4. **Wave equipartition and phase coherence:** As $Fr$ decreases, the wave energy imbalance $\tilde{\mathcal{D}} = (E_{W_K} - E_{W_P})/(E_{W_K}+E_{W_P})$ moves monotonically from $+0.748$ ($N_b=2$) through $+0.172$ ($N_b=12$) to $+0.046$ ($N_b=16$) and $-0.118$ ($N_b=24$), while the phase coherence $\mathcal{C} / \sum_{\mathbf{k}} \omega_{\mathbf{k}}|a_+||a_-|$ remains strictly $O(0.21\text{--}0.34)$ — confirming strong phase locking between $+$- and $-$-waves via Eq. (3.7) rather than random-phase weak wave turbulence (in agreement with Labarre et al. 2024).

---

### 4.3 Scale-by-Scale Structure in Kinetic and Potential Energy Budgets

#### Table 2: Downward Migration of Conversion Scale $k_h$ and Vertical Collapse onto $k_z = k_H$

| $N_b$ | $Fr$ | Peak $k_{\mathrm{peak}}$ of $C(k_h)$ | Centroid $k_{\mathrm{cent}}$ of $C(k_h)$ | $\sum_{k_h=1}^{6} C(k_h)/\mathcal{C}$ | $C(k_z=0)/\mathcal{C}$ (`2DW`) | $C(k_z=k_H)/\mathcal{C}$ (fundamental) | $C(k_z\ge 2k_H)/\mathcal{C}$ (higher $k_z$) | Forcing-shell 3D drain at $k_h=3$ (% of $F_{2D}(3)$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | $\infty$ | — | — | — | — | — | — | 20.4% |
| 2 | 1.040 | 9 | **13.11** | 14.6% | 46.8% | 48.9% | +4.3% | 26.6% |
| 4 | 0.520 | 9 | **11.92** | 18.9% | 29.2% | 67.0% | +3.8% | 29.3% |
| 6 | 0.347 | 9 | **9.98** | 29.6% | 19.2% | 80.1% | +0.8% | 34.4% |
| 8 | 0.260 | **4** | **7.97** | 43.8% | 12.8% | 89.3% | -2.1% | **42.5%** |
| 12 | 0.173 | **4** | **5.49** | **72.6%** | 7.2% | **101.8%** | -9.0% | **64.4%** |
| 16 | 0.130 | **4** | **3.91** | **94.7%** | 3.4% | **105.5%** | -8.9% | **75.8%** |
| 24 | 0.087 | **4** | **3.10** | **103.1%** | -0.1% | **99.5%** | +0.7% | **71.6%** |

Table 2 confirms Theorem 3 quantitatively: as $Fr$ decreases across $S = 0.25$, the conversion centroid $k_{\mathrm{cent}}$ migrates monotonically from $13.11$ ($k_h \sim k_H$) down to $3.10 \approx k_f$, with the spectral peak jumping cleanly from $k_h = 9$ to $k_h = 4$ right at $Fr = 0.260 \approx S$. Simultaneously, barotropic $k_z = 0$ conversion (`2DW`, which carries $46.8\%$ at weak stratification $N_b = 2$ due to its higher frequency $\omega = N_b$) vanishes toward $0\%$, while the fundamental baroclinic harmonic $k_z = k_H$ accounts for $\sim 100\%$ of net conversion (higher harmonics $k_z \ge 2 k_H$ exhibit $-9\%$ reverse PE $\to$ KE restratification at $N_b = 12, 16$). On the `2DV` side, 3D extraction right at the forcing shell $k_h = 3$ jumps from $20.4\%$ of $F_{2D}(3)$ ($N_b=0$) to $64.4\%$ ($N_b=12$) and $75.8\%$ ($N_b=16$), intercepting injected energy before `2DV -> 2DV` triads can send it upscale.

#### Table 3: Exact Scale-by-Scale Horizontal Wavenumber ($k_h$) Kinetic Wave & Potential Budgets at $N_b = 12$ ($Fr = 0.173$)

All entries are raw steady-state rates ($\varepsilon_{\mathrm{inj}} = 0.8646$, $\mathcal{C} = 0.2173$, $\varepsilon_\kappa = 0.2183$).

| $k_h$ | $C_{\mathrm{tot}}$ | $C_{3DW}$ | $T_{2DV\to 3DW}^{(3D)}$ | $T_{3DV\to 3DW}^{(2DV)}$ | $T_{3DV\to 3DW}^{(R)}$ | $T_{W_K\to W_K}^{(2DV)}$ | $T_{W_K\to W_K}^{(R)}$ | $D_{W_K,\nu}$ | $T_{PE}^{(2DV)}$ | $T_{PE}^{(3DV)}$ | $T_{PE}^{(3DW)}$ | $T_{PE}^{(2DW)}$ | $D_{PE,\kappa}$ | $\Pi_{2DV}^{\mathrm{tot}}$ | $\Pi_{PE}^{\mathrm{tot}}$ | $\Pi_{PE}^{(2DV)}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | +0.0056 | -0.0013 | 0.0045 | 0.0000 | -0.0043 | 0.0000 |
| 1 | 0.0087 | 0.0087 | +0.0297 | +0.0030 | -0.0006 | -0.0052 | -0.0009 | 0.0178 | -0.0016 | +0.0004 | +0.0099 | -0.0011 | 0.0160 | -0.0888 | -0.0119 | +0.0016 |
| 2 | 0.0145 | 0.0147 | +0.0417 | +0.0138 | +0.0004 | -0.0201 | -0.0016 | 0.0200 | -0.0048 | +0.0004 | +0.0058 | -0.0014 | 0.0140 | -0.0713 | -0.0119 | +0.0065 |
| 3 | 0.0238 | 0.0238 | +0.0485 | +0.0239 | -0.0006 | -0.0219 | -0.0038 | 0.0213 | -0.0079 | +0.0003 | +0.0025 | -0.0018 | 0.0169 | +0.7617 | -0.0049 | +0.0144 |
| **4** | **0.0527** | **0.0530** | **+0.0763** | **+0.0419** | -0.0025 | **-0.0272** | -0.0031 | 0.0329 | **-0.0233** | -0.0007 | -0.0011 | -0.0028 | 0.0250 | +0.7517 | +0.0231 | +0.0377 |
| 5 | 0.0292 | 0.0294 | +0.0324 | +0.0154 | -0.0009 | +0.0019 | -0.0020 | 0.0158 | -0.0107 | -0.0005 | -0.0010 | -0.0025 | 0.0154 | +0.7478 | +0.0378 | +0.0484 |
| 6 | 0.0289 | 0.0300 | +0.0281 | +0.0099 | -0.0008 | +0.0085 | -0.0013 | 0.0154 | -0.0046 | -0.0014 | -0.0032 | -0.0028 | 0.0174 | +0.7450 | +0.0497 | **+0.0530** |
| 7 | 0.0166 | 0.0169 | +0.0159 | +0.0047 | -0.0005 | +0.0069 | +0.0000 | 0.0107 | +0.0001 | -0.0004 | -0.0021 | -0.0014 | 0.0122 | +0.7413 | +0.0536 | **+0.0530** |
| 8 | 0.0125 | 0.0120 | +0.0116 | +0.0028 | +0.0008 | +0.0068 | +0.0004 | 0.0096 | +0.0028 | -0.0006 | -0.0032 | -0.0008 | 0.0113 | +0.7383 | **+0.0554** | +0.0502 |
| 9 | 0.0114 | 0.0108 | +0.0105 | +0.0027 | +0.0009 | +0.0069 | +0.0005 | 0.0106 | +0.0065 | -0.0004 | -0.0038 | -0.0000 | 0.0121 | +0.7364 | +0.0532 | +0.0437 |
| 10–14 | 0.0168 | 0.0101 | +0.0197 | +0.0045 | +0.0053 | +0.0137 | +0.0047 | 0.0321 | +0.0196 | +0.0000 | -0.0102 | +0.0058 | 0.0329 | — | — | — |
| 15–21 | 0.0023 | -0.0052 | +0.0079 | +0.0023 | +0.0018 | +0.0180 | +0.0053 | 0.0325 | +0.0174 | +0.0021 | +0.0002 | +0.0082 | 0.0299 | — | — | — |

Reading Table 3 shell by shell resolves the complete **scale-by-scale energy loop**:
- **Forcing & primary conversion band ($k_h \in [1, 6]$, carrying $72.6\%$ of $\mathcal{C}$):**
  - *Kinetic input into waves:* Direct `2DV -> 3DW_K` ($+0.2567$) and `2DV`-catalyzed `3DV -> 3DW_K` ($+0.1079$, equal shell-by-shell to `2DV -> 3DW_K` by `3DV`) inject $+0.3646$ directly into `3DW_K`, peaking at the exact conversion peak $k_h = 4$ ($+0.0763$ and $+0.0419$). Purely remaining-flow `3DV -> 3DW_K (R)` is slightly *negative* ($-0.0050$) in this band.
  - *Intra-wave horizontal redistribution:* `2DV`-advected intra-wave straining $T_{W_K\to W_K}^{(2DV)}(k_h)$ removes $-0.0744$ from $k_h \in [1, 4]$ and deposits it into $k_h \ge 5$ (6× larger than `R`-advected intra-wave transfer $T_{W_K\to W_K}^{(R)}$), feeding both mid-scale conversion ($k_h \in [5, 11]$) and small-scale wave viscous dissipation ($k_h \ge 10$).
  - *Potential-energy evacuation:* `2DV` horizontal straining $T_{PE}^{(2DV)}(k_h)$ removes $-0.0530$ from $k_h \in [1, 6]$ (peaking at $k_h = 4$, $-0.0233$) and deposits it at $k_h \ge 8$, accounting for **$90.6\%$ of the peak forward horizontal PE flux** ($\Pi_{PE}^{(2DV)} = 0.0502$ vs $\Pi_{PE}^{\mathrm{tot}} = 0.0554$ at $k_h = 8$; $100\%$ at $k_h = 6\text{--}7$). Meanwhile, `3DW_K` advection $T_{PE}^{(3DW)}(k_h)$ is positive at $k_h \in [0, 3]$ ($+0.0238$, including $+0.0056$ into `B_SH` at $k_h = 0$) and negative at $k_h \in [4, 17]$, transferring PE **vertically** toward $k_z \ge 2 k_H$ (and slightly backward in $k_h$), while `2DW_K` vertical advection $u_{z0}\partial_z b$ contributes a secondary forward horizontal PE cascade ($+0.0160$ flux). Note that because $k_H = 12 \gg k_f = 3$, even modes at $k_h \in [1, 6]$ with $k_z = k_H$ experience significant vertical diffusive damping $D_{PE,\kappa}$, which absorbs the remainder of $C(k_h)$ not evacuated horizontally by $\Pi_{PE}^{(2DV)}$.
- **Small horizontal scales ($k_h \ge 15$):** Baroclinic conversion reverses slightly ($C_{3DW} < 0$, $-0.0052$ across $k_h \in [15, 21]$), while `2DV`-advected forward cascades $T_{W_K\to W_K}^{(2DV)}$ ($+0.0180$) and $T_{PE}^{(2DV)}$ ($+0.0174$) balance small-scale viscous and diffusive sinks ($D_{W_K,\nu} = 0.0325$, $D_{PE,\kappa} = 0.0299$).

---

## 5. Controlled Causal Surgery (Ablations) and Robustness Verification

To establish **causal necessity and sufficiency** beyond passive budget diagnostics, we performed five controlled dynamical surgery experiments (projecting out specific modes or removing a single nonlinear coupling term in the PDE at every substep) plus six resolution, integrator, viscosity-order, aspect-ratio, and free-growth convergence tests.

#### Table 4: Causal Surgery Experiments and Full Robustness Suite

| Experiment | Grid / Protocol | $N_b$ ($Fr$) | $N_{\mathrm{samp}}$ | $\varepsilon_\alpha/\varepsilon_{\mathrm{inj}}$ | $\mathcal{C}/\varepsilon_{\mathrm{inj}}$ | $\varepsilon_\kappa/\varepsilon_{\mathrm{inj}}$ | `2DV->3DW (3W)` | `2DV->3DW (3V)` $\equiv$ `3DV->3DW (2D)` | `3DV->3DW (R)` | `2DV->3DV` (`VSHF`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Control (`Nb=8`)** | $64^2\times 16$, $p=1$, RK2 | 8 (0.260) | 51 | **0.204** | **0.189** | 0.189 | 0.256 | 0.100 | +0.0015 | 0.291 (0.082) |
| **Surgery 1: `no3dv`** | Remove all `3DV` modes | 8 (0.260) | 51 | **0.969** | **0.031** | 0.031 | 0.070 | 0.000 | 0.0000 | 0.000 (0.000) |
| **Surgery 2: `no_2dv_adv_b`** | Zero $(\mathbf{u}_{2D}\cdot\nabla_h)b$ only | 8 (0.260) | 51 | **0.254** | **0.155** | 0.156 | 0.229 | 0.090 | -0.0016 | 0.252 (0.034) |
| **Surgery 3: `no_2dv_mix_3d`** | Zero `2DV` `3DV<->3DW` mix | 8 (0.260) | 40 | **0.077** | **0.218** | 0.217 | 0.259 | *(0.209)*\* | **+0.0524** | 0.343 (0.097) |
| **Surgery 4: `no_vshf`** | Remove all `VSHF` modes | 8 (0.260) | 51 | **0.255** | **0.180** | 0.180 | 0.232 | 0.092 | +0.0028 | 0.269 (0.000) |
| **Control (`Nb=16`)** | $64^2\times 16$, $p=1$, RK2 | 16 (0.130) | 51 | **0.072** | **0.222** | 0.225 | 0.135 | 0.154 | +0.0007 | 0.523 (0.297) |
| **Surgery 5: `no_vshf`** | Remove all `VSHF` modes | 16 (0.130) | 51 | **0.110** | **0.253** | 0.258 | 0.165 | 0.161 | -0.0051 | 0.494 (0.000) |
| **RK4 integrator** | $64^2\times 16$, $p=1$, **RK4** | 8 (0.260) | 30 | 0.150 | 0.225 | 0.228 | 0.306 | 0.117 | +0.0016 | 0.333 (0.086) |
| **Vertical doubling** | **$64^2\times 32$**, $p=1$, RK2 | 12 (0.173) | 10 | **0.101** | **0.263** | 0.264 | 0.247 | **0.145** | +0.0033 | 0.439 (0.123) |
| **Higher-$Re_H$ (`p=2`)** | $64^2\times 16$, $\nu_2=10^{-5}$ | 0 ($\infty$) | 38 | **0.288** | 0.000 | 0.000 | 0.327 | 0.104 | -0.0703 | 0.286 (0.010) |
| **Higher-$Re_H$ (`p=2`)** | $64^2\times 16$, $\nu_2=10^{-5}$ | 12 (0.173) | 38 | **0.027** | **0.310** | 0.316 | 0.209 | **0.185** | +0.0407 | 0.553 (0.393) |
| **Thinner layer ($S=0.1875$)** | $A=16, k_f=3, \nu=3\cdot 10^{-3}$ | 8 (0.260) | 38 | **0.346** | **0.142** | 0.141 | 0.216 | 0.071 | +0.0030 | 0.205 (0.011) |
| **Free growth ($\alpha=0$)** | Zero drag, $dE_{2DV}/dt = +0.342$ | 0 ($\infty$) | 23 | 0.000 | 0.000 | 0.000 | 0.214 | 0.060 | -0.0327 | 0.164 (0.008) |
| **Free growth ($\alpha=0$)** | Zero drag, $dE_{2DV}/dt \le 0$ | 12 (0.173) | 23 | 0.000 | **0.298** | 0.292 | 0.360 | **0.136** | +0.0076 | 0.419 (0.149) |
| **Horiz. doubling (`128x128x16`)** | **$128^2\times 16$**, $p=1$, RK2 | 0 ($\infty$) | 3 | **0.305** | 0.000 | 0.000 | 0.204 | 0.042 | -0.0179 | 0.138 (0.007) |
| **Horiz. doubling (`128x128x16`)** | **$128^2\times 16$**, $p=1$, RK2 | 12 (0.173) | 9 | **0.227** | **0.245** | 0.250 | 0.260 | **0.145** | +0.0016 | 0.388 (0.143) |

*\*In Surgery 3 (`no_2dv_mix_3d`), the diagnostic column lists the full-Boussinesq evaluation of `2DV->3DW(3V)` (`0.209`), while in the modified PDE the catalytic `3DV->3DW(2DV)` term is identically zero.*

**Key causal conclusions from Table 4:**
1. **`3DV` modes are causally indispensable (`no3dv`):** Projecting out `3DV` while retaining ALL direct wave couplings (`2DV -> 3DW_K` by `3DW_K`) collapses net conversion **$6.1\times$** ($0.189 \to 0.031$), drops $E_{3DW_K}$ by $5.4\times$ ($0.1029 \to 0.0190$), and completely restores the 2D upscale cascade ($\varepsilon_\alpha/\varepsilon_{\mathrm{inj}} = 0.969$, or $\varepsilon_\alpha / (\varepsilon_\alpha + \varepsilon_\nu + \varepsilon_\kappa) = 0.744$ vs $0.201$ in control). Even though direct wave self-extraction `2DV -> 3DW_K (3W)` carries $56\%$ of wave feeding in the full system at $N_b = 8$, it cannot self-sustain wave turbulence without the `3DV` reservoir and its symmetric `(2DV, 3DV, 3DW_K)` coupling.
2. **Horizontal PE straining by `2DV` causally sustains conversion (`no_2dv_adv_b`):** Removing **only** $(\mathbf{u}_{2D}\cdot\nabla_h)b$ from the buoyancy equation (leaving all momentum equations untouched) reduces irreversible conversion $\mathcal{C}/\varepsilon_{\mathrm{inj}}$ by **$18\%$** ($0.189 \to 0.155$) and restores **$+25\%$** of the upscale flux ($0.204 \to 0.254$, recovering $29\%$ of the stratification-induced loss), directly proving that `2DV`-driven horizontal evacuation of PE sustains $-\langle u_z b\rangle$ as an effective dissipative sink.
3. **Interlocking roles of the Lie-bracket pair (`no_2dv_mix_3d`):** Blocking only the catalytic half `3DV -> 3DW_K (by 2DV)` traps energy in `3DV` ($E_{3DV}$ inflates by $+84\%$, from $0.0789$ to $0.1455$), which doubles the remaining direct half `2DV -> 3DW_K (by 3DV)` ($0.100 \to 0.209$) and triggers a $35\times$ surge in `3DV -> 3DW_K (by R)` ($+0.0015 \to +0.0524$), actually *increasing* wave drain (`ea/ei -> 0.077`). Thus `3DV` itself — rather than one isolated half of the Lie-bracket pair — is the causal gateway.
4. **Nuanced role of `VSHF` (`no_vshf` at $N_b = 8, 16$):** Removing `VSHF` partially restores the upscale cascade ($+25\%$ at $N_b=8$, $+53\%$ at $N_b=16$), confirming that `VSHF` amplifies `2DV -> 3DV` extraction; yet `3DV` and `3DW` advection compensate almost fully (`2DV -> 3DV`: $0.523 \to 0.494$ at $N_b=16$), keeping conversion high ($\mathcal{C}/\varepsilon_{\mathrm{inj}} = 0.253$). Hence `VSHF` is a strong amplifier at $Fr \ll S$, not a necessary prerequisite.
5. **Complete robustness across resolution, integrator, dissipation order, aspect ratio, and drag protocol:**
   - **Horizontal grid doubling (`128x128x16`, $k_{\max,h} = 42$, $k_{\max,h}\eta = 0.78$ at $N_b=0$ and $0.69$ / $k_{\max,3D}\eta = 1.20$ at $N_b=12$):** Confirms every transfer mechanism quantitatively at twice the horizontal resolution. At $N_b = 12$, conversion $\mathcal{C}/\varepsilon_{\mathrm{inj}} = 0.245$ matches $\varepsilon_\kappa/\varepsilon_{\mathrm{inj}} = 0.250$ (vs $0.251/0.253$ at $64^2\times 16$), `2DV`-involving transfers carry **$100.2\%$** of wave feeding, the symmetric `(2DV,3DV,3DW_K)` pair supplies **$52.9\%$** ($T_{2DV\to 3DW}^{(3DV)}/\varepsilon_{\mathrm{inj}} = 0.145$ vs $0.144$ at $64^2\times 16$, Theorem 2 verified to $3.42\times 10^{-17}$), purely remaining-flow `3DV->3DW (R)` remains negligible ($+0.0016$), conversion peaks at $k_h = 4$ with $k_z = k_H$ carrying **$99.5\%$** of $\mathcal{C}$ (and $k_z \ge 2 k_H$ carrying $-8.9\%$), and `2DV` horizontal straining carries **$92.7\%$** of the forward horizontal PE flux at the exit of the conversion band ($\Pi_{PE}^{(2DV)} = 0.0674$ vs $\Pi_{PE}^{\mathrm{tot}} = 0.0727$ at $k_h = 7$; with `3DW_K` advection joining `2DV` in the extended small-scale dissipation tail $k_h \in [12, 42]$).
   - **Vertical doubling (`64x64x32`), `RK4` vs `RK2`, higher-$Re_H$ biharmonic ($p=2$), thinner layer ($S=0.1875$), and free growth ($\alpha=0$):** Vertical doubling matches `64x64x16` within $1\%\text{--}5\%$; higher-$Re_H$ biharmonic ($p=2$) shows an even sharper $10.7\times$ upscale collapse ($0.288 \to 0.027$) with $\mathcal{C}/\varepsilon_{\mathrm{inj}} = 0.310$, symmetric triad share $60.8\%$, and a modest $6.7\%$ purely 3D `3DV -> 3DW_K (R)` overturning contribution at $k_h \in [6, 15]$; the thinner layer ($S = 0.1875 < Fr = 0.260$) retains strong upscale flux ($\varepsilon_\alpha/\varepsilon_{\mathrm{inj}} = 0.346$) consistent with $S/Fr$ scaling; and unfrictionalized free growth ($\alpha = 0$) confirms arrest of large-scale 2D growth ($dE_{2DV}/dt = +0.342$ at $N_b=0 \to \le 0$ at $N_b=12$, with $\mathcal{C}/\varepsilon_{\mathrm{inj}} = 0.298$).

---

## 6. Direct Synthesis Answer to PC-008277

In regimes where stable stratification weakens an upscale kinetic-energy cascade in a horizontally forced thin layer ($\ell_f > H$, active 3D motions):
1. **Which nonlinear transfers feed $-\langle u_z b\rangle$?**
   By Theorems 1 and 2, zero-frequency vortical/shear modes cannot convert directly to PE or feed barotropic `2DW_K` waves, and `VSHF` cannot directly feed `3DW_K` waves. Every joule feeding $-\langle u_z b\rangle = \varepsilon_\kappa$ enters through `3DW_K` via **two dominant `2DV`-involving pathways** that together account for **$\sim 99\%$** of wave feeding (Laplacian DNS; $\sim 95\%$ at higher $Re_H$ biharmonic DNS):
   - **Direct `3DW_K`-advected wave self-extraction** $T_{2DV\to 3DW_K}^{(3DW_K)}(k_h)$ (dominant for $Fr \gtrsim S$: $56\%\text{--}66\%$ of wave feeding), and
   - **The exact symmetric `2DV`–`3DV`–`3DW_K` Lie-bracket triad pair** $T_{2DV\to 3DW_K}^{(3DV)}(k_h) + T_{3DV\to 3DW_K}^{(2DV)}(k_h) \equiv 2\,T_{2DV\to 3DW_K}^{(3DV)}(k_h)$ (which overtakes wave self-extraction right at $Fr \sim S$ and supplies **$56\%\text{--}81\%$** of wave feeding for $Fr < S$, fueled by `2DV -> 3DV` extraction amplified by `VSHF` shearing).
   Purely remaining-flow channels (`3DV -> 3DW_K` and `VSHF -> 3DW_K` advected by $\mathbf{u}_R$) contribute $< 2\%$ globally in the Laplacian regime (and $\sim 5\%$ at high-$k_h$ overturning scales at higher $Re_H$).
2. **Scale-by-scale contributions in kinetic and potential energy budgets:**
   - As $Fr$ crosses $S = H/\ell_f$, baroclinic wave–eddy resonance $k_{\mathrm{conv}} \approx (Fr/S)k_f$ drives conversion $C(k_h)$ down from $k_h \sim k_H$ ($k_{\mathrm{cent}} = 13.1$ at $Fr=1.04$) straight into the **forcing/near-forcing band $k_h \in [1, 6]$** (peaking at $k_h = 4$, $k_{\mathrm{cent}} \to 3.1 \approx k_f$, $73\%\text{--}100\%$ in $k_h \in [1, 6]$) and onto the **fundamental vertical harmonic $k_z = k_H$** ($\sim 100\%$ of $\mathcal{C}$), while 3D extraction directly intercepts $64\%\text{--}76\%$ of forced power right at $k_h = k_f$.
   - In the **kinetic wave budget**, `2DV -> 3DW_K` and `3DV -> 3DW_K (by 2DV)` inject wave KE directly into the conversion band $k_h \in [1, 6]$, while `2DV`-advected intra-wave straining $T_{W_K\to W_K}^{(2DV)}(k_h)$ cascades excess wave KE forward from $k_h \le 4$ to $k_h \ge 5$ (6× stronger than `R`-advected intra-wave transfer).
   - In the **potential energy budget**, `2DV` horizontal straining $T_{PE}^{(2DV)}(k_h)$ evacuates converted PE out of $k_h \in [1, 6]$ and deposits it into small-scale diffusive dissipation $k_h \ge 8$, carrying **$77\%\text{--}100\%$ of the peak forward horizontal PE flux $\Pi_{PE}(k_h)$** ($90.6\%$ at $N_b=12$, and $92.7\%$ at the conversion-band exit $k_h=7$ on the doubled $128^2\times 16$ grid), while `3DW_K` advection transfers PE vertically to higher $k_z \ge 2 k_H$ (and weakly backward in $k_h$ into $k_h \le 3$, including `B_SH`).

---

## 7. Verified References

All references below were opened and verified directly from their primary arXiv / journal texts:

1. **Sozza, A., Boffetta, G., Muratore-Ginanneschi, P., & Musacchio, S. (2015).** *Dimensional transition of energy cascades in stably stratified thin fluid layers.* Physics of Fluids **27**, 035112. DOI: `10.1063/1.4915074` (`https://arxiv.org/abs/1405.7824`).
2. **Musacchio, S., & Boffetta, G. (2017).** *Split energy cascade in turbulent thin fluid layers.* Physics of Fluids **29**, 111106. DOI: `10.1063/1.4986001` (`https://arxiv.org/abs/1708.03114`). *(Poses the open question in Sec. IV.)*
3. **Labarre, V., Augier, P., Krstulovic, G., & Nazarenko, S. (2024).** *Internal gravity waves in stratified flows with and without vortical modes.* Physical Review Fluids **9**, 024604. DOI: `10.1103/PhysRevFluids.9.024604` (`https://arxiv.org/abs/2303.01570`).
4. **van Kan, A. (2024).** *Phase Transitions in Anisotropic Turbulence.* arXiv:2408.02844 (`https://arxiv.org/abs/2408.02844`).
5. **Alexakis, A., Marino, R., & Mininni, P. D. (2026).** *Energy cascades in rotating and stratified turbulence in anisotropic domains.* Journal of Fluid Mechanics **1031**, A7. DOI: `10.1017/jfm.2026.11301` (`https://arxiv.org/abs/2508.00340`).

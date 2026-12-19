# Partial Result: Topological Classification and Bulk–Boundary Correspondence of Two-Dimensional Nonlinear Chern Insulators Beyond Linear-Coupling Strength (PC-005030)

## 1. Executive Summary and Main Results (Partial Result)

We present a **partial analytical and numerical solution** to the open problem **PC-005030** concerning conservative, $U(1)$-equivariant nonlinear stationary eigenvalue problems (NLEPs) on two-dimensional lattices in Altland–Zirnbauer symmetry class A—exemplified by the Kerr Qi–Wu–Zhang (QWZ) models—at nonlinear shifts comparable to or larger than the hopping energies ($|g|w \gtrsim t$).

The problem asks two precise questions:
1. *For a specified stationary bulk state and normalization, when does the nonlinear Chern number $C_{\mathrm{NL}}(w)$ of an isolated Bloch branch still predict boundary spectral flow in a strip at $|g|w \gtrsim t$?*
2. *When it fails, what real-space criterion relates the bulk states to gap-crossing boundary branches that persist under small allowed perturbations?*

We organize our results into analytical theorems (Theorems 1, 2, 3.1, 3.2, 4A, 4B), a heuristic illustration (2.1), and high-precision numerical findings (3.3, 3.4), verified to $\le 10^{-13}$ Newton residuals in `verify_all.py`:

| Problem Level | When $C_{\mathrm{NL}}(w)$ Predicts Strip Spectral Flow at $|g|w \gtrsim t$ | Identified Failure Mechanisms at $|g|w \gtrsim t$ | Real-Space Sufficiency & Obstruction Criteria |
| :--- | :--- | :--- | :--- |
| **Level I: Frozen-Background (Probe) Problem** $H_{\mathrm{eff}}[\Psi_{\mathrm{bg}}]\phi = E\phi$ | **Theorem 1:** Holds for arbitrarily large $|g|w$ iff (i) $\Psi_{\mathrm{bg}}$ is a periodic Bloch state whose induced operator $H_{\mathrm{eff}}[\Psi_{\mathrm{bg}}]$ is gapped at $E_0$, (ii) the strip potential converges to $V_{\mathrm{NL}}(\Psi_{\mathrm{bg}})$ in the bulk (compact difference), and (iii) $V_{\mathrm{NL}}$ is **branch-uniform** (or $C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0) = C_{\mathrm{NL}}(w)$). | **(F1) State selectivity (Theorem 3.1):** In orbital-selective Hamiltonian Kerr QWZ (Model IIa), two Bloch states $\Psi_{(0,0)}$ and $\Psi_{(\pi,\pi)}$ on the *same* smooth branch ($C_{\mathrm{NL}} = -1$) yield $C_{\mathrm{eff}} = -1$ vs $C_{\mathrm{eff}} = 0$. Also fails if $\Psi_{\mathrm{bg}}$ is a localized bulk soliton ($C_{\mathrm{eff}} = C_{\mathrm{lin}}$). | **Theorem 4A (Spectral-Localizer Collar + Fréchet Back-Action Bound):** Evaluate $C^{\mathrm{L}}_{(x,y,E)}(H_{\mathrm{eff}})$ and $\mu_\kappa$ on a bulk collar $\mathcal{A}_{\mathrm{bulk}}$ avoiding soliton cores. Guarantees exact flux spectral flow $\mathrm{SF} = |C^{\mathrm{L}}|$ even when an exact 2D bulk soliton closes the global gap to $0$, and persists whenever $\epsilon(\|\delta H\| + 2 L_V\Gamma_{\mathrm{bg}}\|\delta H\Psi_{\mathrm{bg}}\|) < \mu_0$. |
| **Level II: Self-Consistent Strip NLEP** $H_{\mathrm{NL}}(k_y;\psi)\psi = E\psi$, $\mathcal{N}(\psi)=w$ | **Theorem 2 (Conditional Sufficient Criterion):** Holds at $|g|w \gtrsim t$ (including $C_{\mathrm{NL}}(w) \ne C_{\mathrm{lin}}$) **assuming** the homotopy $H_{\mathrm{NL}}^{(s)} = H_{\mathrm{ref}} + s(V_{\mathrm{NL}}(\psi) - V_{\mathrm{bulk}}(w))$ from $H_{\mathrm{ref}} = H_0 + V_{\mathrm{bulk}}(w)$ keeps the localization boundary $\partial\Omega_{\mathrm{left}}$ solution-free at $E_0$ (Heuristically illustrated for saturated Model I-sat in Illustration 2.1). Then $\deg(\mathcal{F}_{E_0}, \Omega_{\mathrm{left}}, 0) = \pm C_{\mathrm{NL}}(w)$. Notice that boundary-avoidance is **assumed**, not derived from bulk data alone. | **(F2) Compact-tail & period-doubling cascade (Theorem 3.2):** For $V_{\mathrm{NL}}(0)=0$, $\ell^2$-edge tails see $H_0$; continuum-Dirac uniform-tail modes blow up as $e^{2|\kappa|(w-w_c)L}$ and on lattices undergo an exact flip bifurcation at $|g_{\mathrm{eff}}|w_c = t$ into period-2 dimerized bulk tails ($|\mu| \in (2,\sqrt{5})$) and escape ($|\mu| > 3\sqrt{3}/2$). **(F3) Self-induced edge state over a linearly trivial bulk (Numerical Finding 3.3, $L_x=14,20,26$, fixed $W=2.5$, $g w_{\mathrm{avg}} < t$):** $C_{\mathrm{NL}}(w_{\mathrm{avg}}) = C_{\mathrm{lin}} = 0$ with bulk $u_{\mathrm{eff}} \approx -2.49$, yet a self-induced boundary domain wall ($u_{\mathrm{eff}}(1)=-0.6271$) yields persistent chiral flow (Leykam–Chong 2016; Maczewsky et al. 2020 mechanism; does **not** probe bulk $|g|w \gtrsim t$). **(F4) Bulk-soliton escape & snaking folds (Numerical Finding 3.4, $L_x=14,20$):** Coexisting in-gap bulk solitons open an escape channel across $\partial\Omega_{\mathrm{left}}$; the **traced continuation branch** detaches into a bulk soliton around $E \approx 0.87$ ($E_{\max} \approx 0.882$–$0.887 < 1.0$) and does not reach $(0.89, 1.00)$ even when $C_{\mathrm{NL}} = C_{\mathrm{lin}} = -1$ (full degree $d_{\mathrm{left}}(E)$ over all solutions in $\Omega_{\mathrm{left}}$ is not computed). | **Theorem 4B (Coupled Real-Space Sufficiency & Fold-Obstruction Criterion):** Findings 3.3–3.4 illustrate (at $g w_{\mathrm{avg}} < t$ for Finding 3.3 and along the traced branch for Finding 3.4) how bulk invariants alone can miss self-induced edge states or homoclinic-snaking detachment. **Sufficient conditions** for persistence under small allowed $U(1)$-equivariant perturbations are a nondegenerate real-linear Fréchet Jacobian $\sigma_{\min}(J_E) \ge \gamma_{\mathrm{NL}} > 0$ (Kantorovich threshold $\epsilon_*$) and/or nonzero oriented real-space boundary degree $d_{\mathrm{edge}}(E) = \sigma_0\deg(\mathcal{F}_E, \Omega_{\mathrm{edge}}, 0) \ne 0$; conversely, **codimension-1** energy-fold pairs ($d_{\mathrm{edge}} = 0$) are annihilated by arbitrarily small shifts $\delta H = \pm\epsilon I$. |

---

## 2. Mathematical Setting, Benchmark Models, and Normalization Taxonomy

### 2.1 Conservative $U(1)$-Equivariant 2D Stationary NLEP

Let $\Lambda \subseteq \mathbb{Z}^2$ be a 2D lattice (bulk $\mathbb{Z}^2$, half-plane $\mathbb{Z}_{\ge 1}\times\mathbb{Z}$, strip $\{1,\dots,L_x\}\times\mathbb{Z}$, or finite sample $\{1,\dots,L_x\}\times\{1,\dots,L_y\}$) with $M$ internal degrees of freedom per unit cell ($\Psi(\mathbf{r}) \in \mathbb{C}^M$). We study conservative, $U(1)$-equivariant stationary nonlinear eigenvalue problems in class A:
$$
H_{\mathrm{NL}}(\Psi)\,\Psi = E\,\Psi, \qquad H_{\mathrm{NL}}(\Psi) = H_0 + V_{\mathrm{NL}}(\Psi), \tag{2.1}
$$
where:
1. $H_0$ is a finite-range Hermitian tight-binding Hamiltonian with characteristic hopping scale $t > 0$ (translation-invariant in the bulk, no discrete symmetries beyond class A).
2. $V_{\mathrm{NL}}(\Psi)$ is a smooth, local (finite-range), Hermitian state-dependent operator satisfying $U(1)$-invariance $V_{\mathrm{NL}}(e^{i\theta}\Psi) = V_{\mathrm{NL}}(\Psi)$ for all $\theta \in \mathbb{R}$, and translation equivariance in the bulk. Hermiticity of $H_{\mathrm{NL}}(\Psi)$ guarantees real eigenvalues $E \in \mathbb{R}$ and exact $L^2$-norm conservation $\frac{d}{dt}\|\Psi\|_2^2 = 0$ under $i\partial_t\Psi = H_{\mathrm{NL}}(\Psi)\Psi$.

For periodic Bloch solutions $\Psi_{\mathbf{k}}(\mathbf{r}) = e^{i\mathbf{k}\cdot\mathbf{r}} u(\mathbf{k})$ with fixed cell squared norm $\|u(\mathbf{k})\|_2^2 = w > 0$, Eq. (2.1) reduces to $H_{\mathrm{NL}}(\mathbf{k}; u(\mathbf{k})) u(\mathbf{k}) = E(\mathbf{k}) u(\mathbf{k})$. When a smooth rank-1 (or rank-$r$) branch $u(\mathbf{k})$ is isolated across the Brillouin zone $\mathbb{T}^2$, its nonlinear Chern number [Sone et al., Nat. Phys. 20, 1164 (2024)] is
$$
C_{\mathrm{NL}}(w) = \frac{1}{2\pi i}\int_{\mathbb{T}^2} \mathrm{Tr}\!\Big(P_w(\mathbf{k})\big[\partial_{k_x} P_w(\mathbf{k}),\, \partial_{k_y} P_w(\mathbf{k})\big]\Big)\,d^2k \in \mathbb{Z}, \qquad P_w(\mathbf{k}) = \frac{1}{w}|u(\mathbf{k})\rangle\langle u(\mathbf{k})|. \tag{2.2}
$$

### 2.2 Four Benchmark Kerr Qi–Wu–Zhang Models

The linear QWZ bulk Hamiltonian [Qi–Wu–Zhang, PRB 74, 085308 (2006)] with hopping $t = 1$ ($M = 2$) is
$$
H_0(\mathbf{k}) = (u + \cos k_x + \cos k_y)\,\sigma_z + \sin k_x\,\sigma_x + \sin k_y\,\sigma_y, \tag{2.3}
$$
whose linear Chern number of the lower band is $C_{\mathrm{lin}} = -1$ for $u \in (-2, 0)$, $+1$ for $u \in (0, 2)$, and $0$ for $|u| > 2$. In real space on a strip $x \in \{1,\dots,L_x\}$ at conserved transverse momentum $k_y \in \mathbb{S}^1$,
$$
(H_0(k_y)\psi)(x) = T_- \psi(x-1) + \big[(u + \cos k_y)\sigma_z + \sin k_y\,\sigma_y\big]\psi(x) + T_+ \psi(x+1), \tag{2.4}
$$
with $T_\pm = \frac{1}{2}(\sigma_z \mp i\sigma_x)$ and open boundary conditions $\psi(0) = \psi(L_x+1) = 0$.

We analyze four canonical on-site nonlinearities (all Hermitian, conservative, $U(1)$-equivariant):
- **Model I (Staggered-norm Kerr QWZ, Sone et al. Eq. (4)):**
  $$V_{\mathrm{NL}}^{\mathrm{I}}(\Psi)(\mathbf{r}) = g\big(|\Psi_1(\mathbf{r})|^2 + |\Psi_2(\mathbf{r})|^2\big)\,\sigma_z.$$
  Conserves $\|\Psi\|_2^2$ (note: it is *not* symplectic-Hamiltonian because Schwarz symmetry of second Wirtinger derivatives fails: $\partial_{\Psi_2^*}(g(|\Psi_1|^2+|\Psi_2|^2)\Psi_1) = +g\Psi_1\Psi_2 \ne -g\Psi_1\Psi_2 = \partial_{\Psi_1^*}(-g(|\Psi_1|^2+|\Psi_2|^2)\Psi_2)$). Its Bloch bands are exact for all $g, w$ with effective mass $u_{\mathrm{eff}} = u + gw$ and remain globally gapped for all $u + gw \notin \{-2, 0, 2\}$, even when $|g|w \gg t$.
- **Model IIb (Hamiltonian staggered on-site Kerr QWZ, Sone et al. Eq. (S55)):**
  $$V_{\mathrm{NL}}^{\mathrm{IIb}}(\Psi)(\mathbf{r}) = g\,\mathrm{diag}\big(|\Psi_1(\mathbf{r})|^2,\,-|\Psi_2(\mathbf{r})|^2\big) = \frac{g}{2}\big(|\Psi_1|^2+|\Psi_2|^2\big)\sigma_z + \frac{g}{2}\big(|\Psi_1|^2-|\Psi_2|^2\big)I_2.$$
  Strictly symplectic-Hamiltonian with conserved energy $\mathcal{E}[\Psi] = \langle\Psi, H_0\Psi\rangle + \frac{g}{2}\sum_{\mathbf{r}}(|\Psi_1|^4 - |\Psi_2|^4)$. Its Bloch eigenvectors match Model I at half coupling $g_{\mathrm{eff}} = g/2$ ($u_{\mathrm{eff}} = u + gw/2$), while eigenvalues are shifted by $\frac{g}{2}(|\psi_1|^2 - |\psi_2|^2)$.
- **Model IIa (Hamiltonian uniform on-site Kerr QWZ):**
  $$V_{\mathrm{NL}}^{\mathrm{IIa}}(\Psi)(\mathbf{r}) = g\,\mathrm{diag}\big(|\Psi_1(\mathbf{r})|^2,\,|\Psi_2(\mathbf{r})|^2\big) = \frac{g}{2}\big(|\Psi_1|^2+|\Psi_2|^2\big)I_2 + \frac{g}{2}\big(|\Psi_1|^2-|\Psi_2|^2\big)\sigma_z.$$
  Strictly symplectic-Hamiltonian with $\mathcal{E}[\Psi] = \langle\Psi, H_0\Psi\rangle + \frac{g}{2}\sum_{\mathbf{r}}(|\Psi_1|^4 + |\Psi_2|^4)$—the standard bosonic Gross–Pitaevskii / photonic Kerr interaction. Because $V_{\mathrm{NL}}^{\mathrm{IIa}}$ couples to the sublattice polarization $s_z(\mathbf{k}) = |u_1(\mathbf{k})|^2 - |u_2(\mathbf{k})|^2$, it is *orbital-selective*.
- **Model I-sat (Saturated staggered-norm Kerr QWZ, Sone et al. Eq. (S49)):**
  $$V_{\mathrm{NL}}^{\mathrm{sat}}(\Psi)(\mathbf{r}) = g_{\mathrm{sat}}\,\frac{c\big(|\Psi_1(\mathbf{r})|^2 + |\Psi_2(\mathbf{r})|^2\big)}{1 + c\big(|\Psi_1(\mathbf{r})|^2 + |\Psi_2(\mathbf{r})|^2\big)}\,\sigma_z \qquad (c > 0).$$
  Bounded nonlinearity with saturation shift $|g_{\mathrm{sat}}|$ that may exceed the hopping scale $t = 1$.

### 2.3 Normalization Taxonomy and Two Strip Formulations

Because a bulk Bloch state has fixed norm $w$ *per unit cell* (total strip norm $W = L_x w \to \infty$ as $L_x \to \infty$) whereas an edge-localized state concentrates its norm within $O(\xi)$ cells of the boundary, the strip problem depends fundamentally on both the operational formulation and the normalization $\mathcal{N}_{L_x}(\psi) = w$:
1. **Frozen-background (probe) strip problem:** Fix a specified stationary bulk state $\Psi_{\mathrm{bg}}$ (cell norm $w$) and evaluate the linear self-consistent strip operator $H_{\mathrm{eff}}(k_y; \Psi_*) = H_0(k_y) + V_{\mathrm{NL}}(\Psi_*)$, where $\Psi_*$ approaches $\Psi_{\mathrm{bg}}$ in the strip interior (the pump–probe setting of Wong–Loring–Cerjan, PRB 108, 195142 (2023)).
2. **Self-consistent nonlinear strip NLEP:** Solve $H_{\mathrm{NL}}(k_y;\psi)\psi = E\psi$ on $x \in \{1,\dots,L_x\}$ subject to one of:
   - **(N-tot):** Fixed total strip norm $\|\psi\|_2^2 = W_0$ (independent of $L_x$);
   - **(N-avg):** Fixed strip-average cell norm $\frac{1}{L_x}\|\psi\|_2^2 = w$ (i.e., $W = L_x w$);
   - **(N-max / N-edge):** Fixed peak or boundary cell norm $\max_x \|\psi(x)\|_2^2 = w$ (or $\|\psi(1)\|_2^2 = w$);
   - **(N-asymp):** Half-plane asymptotic cell norm $\lim_{x\to\infty}\|\psi(x)\|_2^2 = w_\infty$.

---

## 3. Part A: When $C_{\mathrm{NL}}(w)$ Still Predicts Strip Boundary Spectral Flow at $|g|w \gtrsim t$

### 3.1 Theorem 1 (Frozen-Background Strong-Nonlinearity Bulk–Boundary Correspondence)

**Theorem 1.** *Let $\Psi_{\mathrm{bg}}$ be a specified stationary periodic Bloch state on $\mathbb{Z}^2$ with cell squared norm $w$, belonging to an isolated Bloch branch with nonlinear Chern number $C_{\mathrm{NL}}(w)$. Let $H_{\mathrm{eff}}^{\mathrm{bulk}}(\mathbf{k}; \Psi_{\mathrm{bg}}) = H_0(\mathbf{k}) + V_{\mathrm{NL}}(\Psi_{\mathrm{bg}})$ be its frozen-background effective bulk operator, assumed gapped at energy $E_0 \notin \sigma(H_{\mathrm{eff}}^{\mathrm{bulk}}(\Psi_{\mathrm{bg}}))$, with spectral-projection Chern number $C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0) \in \mathbb{Z}$. Let $H_{\mathrm{eff}}^+(k_y; \Psi_*)$ be a half-plane realization such that $K(k_y) := H_{\mathrm{eff}}^+(k_y; \Psi_*) - T_+(H_{\mathrm{eff}}^{\mathrm{bulk}}(\cdot, k_y; \Psi_{\mathrm{bg}}))$ is compact on $\ell^2(\mathbb{Z}_{\ge 1}; \mathbb{C}^M)$ and norm-continuous in $k_y \in \mathbb{S}^1$ (e.g., $\Psi_*(x) \to \Psi_{\mathrm{bg}}(x)$ as $x \to \infty$).*

*Then, regardless of the size of $|g|w / t$ and regardless of whether $H_{\mathrm{NL}}$ admits coexisting localized bulk solitons at $E_0$:*
1. *The exact boundary spectral flow of $H_{\mathrm{eff}}^+(k_y; \Psi_*)$ across $E_0$ as $k_y$ winds once around $\mathbb{S}^1$ equals $C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0)$.*
2. *Consequently, $C_{\mathrm{NL}}(w)$ predicts this probe boundary spectral flow **if and only if** $C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0) = C_{\mathrm{NL}}(w)$. In particular, this identity holds unconditionally whenever $V_{\mathrm{NL}}$ is **branch-uniform**—meaning $V_{\mathrm{NL}}(u(\mathbf{k})) = V_{\mathrm{bulk}}(w) + c(\mathbf{k}) I_M$ with $V_{\mathrm{bulk}}(w)$ independent of $\mathbf{k}$ (as in Models I, IIb, and I-sat)—and $E_0$ lies in the spectral gap of $H_0(\mathbf{k}) + V_{\mathrm{bulk}}(w)$.*

**Proof.** For fixed $\Psi_{\mathrm{bg}}$, the operator $H_{\mathrm{eff}}^{\mathrm{bulk}}(\mathbf{k}; \Psi_{\mathrm{bg}})$ is a finite-range Hermitian periodic tight-binding Hamiltonian on $\mathbb{Z}^2$ (coexisting localized bulk solitons are *other* solutions of Eq. (2.1) and do not enter $\sigma(H_{\mathrm{eff}}^{\mathrm{bulk}}[\Psi_{\mathrm{bg}}])$). Because $K(k_y)$ is compact and norm-continuous in $k_y$, Weyl's essential spectrum theorem gives $\sigma_{\mathrm{ess}}(H_{\mathrm{eff}}^+(k_y; \Psi_*)) = \sigma_{\mathrm{ess}}(T_+(H_{\mathrm{eff}}^{\mathrm{bulk}}))$, which avoids $E_0$. By the Toeplitz index / spectral flow theorem for class-A 2D insulators, the net boundary spectral flow across $E_0$ is invariant under norm-continuous paths of compact perturbations and equals the Chern number $C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0)$ of the spectral projector $P_{< E_0}(H_{\mathrm{eff}}^{\mathrm{bulk}}(\cdot; \Psi_{\mathrm{bg}}))$. When $V_{\mathrm{NL}}(u(\mathbf{k})) = V_{\mathrm{bulk}}(w) + c(\mathbf{k})I_M$, the eigenprojectors $P_w(\mathbf{k})$ of the nonlinear Bloch branch coincide identically with the spectral eigenprojectors of $H_0(\mathbf{k}) + V_{\mathrm{bulk}}(w)$ for all $\mathbf{k} \in \mathbb{T}^2$, forcing $C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0) = C_{\mathrm{NL}}(w)$. $\square$

---

### 3.2 Theorem 2 (Exact Nonlinear Brouwer Degree Conservation and Strong-Nonlinearity Self-Consistent Continuation)

Why does the weak-nonlinearity theorem of Sone et al. (2024) break down at $|g|w \gtrsim t$? Because it homotopes $H_0 + s V_{\mathrm{NL}}(\psi)$ to the *unperturbed linear* operator $H_0$, requiring $\|V_{\mathrm{NL}}(\psi)\| < \Delta_{\mathrm{lin}}/2$ and thereby forcing $C_{\mathrm{NL}}(w) = C_{\mathrm{lin}}$. To reach $|g|w \gtrsim t$ and genuinely nonlinearity-induced phases ($C_{\mathrm{NL}}(w) \ne C_{\mathrm{lin}}$), we instead homotope the *spatial fluctuation* around the bulk-shifted linear reference operator.

#### 3.2.1 Exact Square $(2N+2) \times (2N+2)$ Fixed-Energy Formulation and Linear Orientation Sign

On a finite strip of width $L_x$ ($N = M L_x$), fix a target energy $E_0 \in \mathbb{R}$, normalization constraint $\mathcal{N}_{L_x}(\psi) = w$ (smooth with $\nabla\mathcal{N}_{L_x}(\psi) \ne 0$ and $\mathcal{N}_{L_x}(e^{i\theta}\psi) = \mathcal{N}_{L_x}(\psi)$), and local phase-orthogonality gauge $\operatorname{Im}\langle\psi_{\mathrm{ref}}, \psi\rangle = 0$ with $\psi_{\mathrm{ref}} \ne 0$. Because $H_{\mathrm{NL}}(k_y; \psi)$ is Hermitian, the real identity $\operatorname{Im}\langle\psi, (H_{\mathrm{NL}}(k_y; \psi) - E_0)\psi\rangle \equiv 0$ leaves $2N - 1$ independent real equations in $(H_{\mathrm{NL}} - E_0)\psi = 0$. Introducing an auxiliary real Lagrange multiplier $\mu \in \mathbb{R}$, define the smooth map $\mathcal{F}_{E_0}: \mathbb{R}^{2N+2} \to \mathbb{R}^{2N+2}$ on unknowns $z = (\operatorname{Re}\psi, \operatorname{Im}\psi, \mu, k_y)$ by
$$
\mathcal{F}_{E_0}(z) := \begin{pmatrix}
\operatorname{Re}\!\big[(H_{\mathrm{NL}}(k_y;\psi) - E_0 - i\mu)\psi\big] \\
\operatorname{Im}\!\big[(H_{\mathrm{NL}}(k_y;\psi) - E_0 - i\mu)\psi\big] \\
\mathcal{N}_{L_x}(\psi) - w \\
\operatorname{Im}\langle\psi_{\mathrm{ref}}, \psi\rangle
\end{pmatrix} = 0. \tag{3.1}
$$

**Lemma 2.1 (Exact Equivalence and Canonical Orientation).**
1. *Every zero $z_* = (\operatorname{Re}\psi_*, \operatorname{Im}\psi_*, \mu_*, k_y^*)$ of $\mathcal{F}_{E_0}$ with $\psi_* \ne 0$ satisfies $\mu_* = 0$ identically, and hence is an exact solution of $H_{\mathrm{NL}}(k_y^*; \psi_*)\psi_* = E_0\psi_*$ with $\mathcal{N}_{L_x}(\psi_*) = w$.*
2. *For any linear strip Hamiltonian $H_{\mathrm{ref}}(k_y)$ with simple isolated eigenstate $(H_{\mathrm{ref}}(k_y^*) - E_0)\psi_* = 0$, standard normalization $\mathcal{N}_{L_x}(\psi) = \|\psi\|_2^2 - W$, and canonical gauge $\psi_{\mathrm{ref}} = \psi_*$, the square $(2N+2)\times(2N+2)$ Jacobian $J_{E_0} := D_z \mathcal{F}_{E_0}(z_*)$ has determinant sign*
   $$
   \operatorname{sgn}\det J_{E_0} = \sigma_0 \operatorname{sgn}\!\big(E'(k_y^*)\big), \qquad \sigma_0 \in \{+1, -1\} \text{ a fixed coordinate-ordering sign independent of } (\psi_*, k_y^*). \tag{3.2}
   $$

**Proof.** Taking the inner product $\langle\psi_*, (H_{\mathrm{NL}} - E_0 - i\mu_*)\psi_*\rangle = 0$ and taking imaginary parts yields $-\mu_*\|\psi_*\|_2^2 = 0$, hence $\mu_* = 0$ since $H_{\mathrm{NL}}$ is Hermitian and $\psi_* \ne 0$.

For part (2), work in an orthonormal real basis of $\mathbb{C}^N$ aligned with $\psi_* = \sqrt{W} e_1$, decomposing $\delta\psi = (\alpha + i\beta) e_1 + \delta\psi_\perp$ with $\delta\psi_\perp \perp e_1$. In the ordered variables $(\delta\psi_\perp^{\mathrm{Re}}, \delta\psi_\perp^{\mathrm{Im}}, \alpha, \beta, \delta\mu, \delta k_y)$ and equations $(\perp\mathrm{Re}, \perp\mathrm{Im}, \parallel\mathrm{Re}, \parallel\mathrm{Im}, \mathcal{N}, \mathrm{gauge})$, the Jacobian is block-triangular:
- The transverse $2(N-1)\times 2(N-1)$ block is the realification $\mathcal{R}(A_\perp)$ of the invertible Hermitian matrix $A_\perp = (H_{\mathrm{ref}}(k_y^*) - E_0)\big|_{e_1^\perp}$, whose real determinant satisfies
  $$\det_{\mathbb{R}} \mathcal{R}(A_\perp) = \big(\det_{\mathbb{C}} A_\perp\big)^2 > 0$$
  strictly, regardless of the eigenvalue signs of $A_\perp$!
- The remaining $4 \times 4$ longitudinal block on $(\alpha, \beta, \delta\mu, \delta k_y)$ is:
  $$B_4 = \begin{pmatrix}
  0 & 0 & 0 & \sqrt{W}\,E'(k_y^*) \\
  0 & 0 & -\sqrt{W} & 0 \\
  2\sqrt{W} & 0 & 0 & 0 \\
  0 & W & 0 & 0
  \end{pmatrix},$$
  since $\langle e_1, \partial_{k_y} H_{\mathrm{ref}}(k_y^*) e_1\rangle = E'(k_y^*)$ by the Hellmann–Feynman theorem, $\partial_\mu(-i\mu\sqrt{W} e_1) = -i\sqrt{W} e_1$, $\partial_\alpha(\|\psi\|^2) = 2\sqrt{W}$, and $\partial_\beta \operatorname{Im}\langle\sqrt{W}e_1, (\alpha+i\beta)e_1\rangle = W$. Expanding $\det B_4$:
  $$\det B_4 = +2 W^{5/2}\, E'(k_y^*).$$
Because the real orthonormal basis change from the lattice basis to $(e_1, \dots, e_N)$ is achieved by a complex unitary $U \in U(N)$ whose realification $\mathcal{R}(U) \in SO(2N)$ has $\det_{\mathbb{R}}\mathcal{R}(U) = |\det_{\mathbb{C}} U|^2 = +1$, the sign of $\det J_{E_0}$ equals $\sigma_0 \operatorname{sgn}(E'(k_y^*))$ with a universal fixed permutation sign $\sigma_0$ (equal to $+1$ in the ordering above, and fixed globally in the coordinate ordering of `verify_all.py`). $\square$

*(Remark: Crucially, in a **nonlinear** problem, the transverse Fréchet block $D_{\psi_\perp}\big[(H_{\mathrm{NL}} - E_0)\psi\big]$ is only $\mathbb{R}$-linear rather than $\mathbb{C}$-linear, so $\det_{\mathbb{R}}$ of the transverse block is NOT guaranteed to be positive—it can change sign at pitchfork or fold bifurcations!)*

#### 3.2.2 Theorem 2 (Conditional Homotopy Degree Correspondence Beyond Linear Coupling)

Suppose the bulk Bloch branch at cell norm $w$ is branch-uniform with $V_{\mathrm{NL}}(u(\mathbf{k})) = V_{\mathrm{bulk}}(w) + c(\mathbf{k})I_M$, and let $H_{\mathrm{ref}}(\mathbf{k}) := H_0(\mathbf{k}) + V_{\mathrm{bulk}}(w)$ be the bulk-shifted linear Chern insulator with bulk Chern number $C_{\mathrm{ref}} = C_{\mathrm{NL}}(w)$ across a gap containing $E_0$. Consider the fluctuation homotopy on a strip of width $L_x \gg \xi_{\mathrm{ref}}$:
$$
H_{\mathrm{NL}}^{(s)}(k_y; \psi) := H_{\mathrm{ref}}(k_y) + s\big(V_{\mathrm{NL}}(\psi) - V_{\mathrm{bulk}}(w)\big), \qquad s \in [0, 1]. \tag{3.3}
$$
Let $\Omega_{\mathrm{left}} \subset (\mathbb{C}^N / U(1)) \times \mathbb{S}^1$ be a bounded open domain isolating left-edge localized states (e.g., $\Omega_{\mathrm{left}} = \{([\psi], k_y) : \mathcal{W}_{\mathrm{left}}(\psi) > \eta_0\}$, where $\mathcal{W}_{\mathrm{left}}(\psi) = \sum_{x=1}^{\ell} \|\psi(x)\|_2^2 / \|\psi\|_2^2$ for a boundary collar thickness $\ell \ll L_x$ and threshold $\eta_0 \in (1/2, 1)$).

**Theorem 2 (Conditional Strong-Nonlinearity Self-Consistent Degree Correspondence).** *Fix $E_0$ in the bulk gap of $H_{\mathrm{ref}}$ and normalization $\mathcal{N}_{L_x}(\psi) = w$. **Conditional hypothesis:** Assume that along the homotopy $s \in [0, 1]$ in Eq. (3.3), no solution of $\mathcal{F}_{E_0}^{(s)} = 0$ crosses the localization boundary $\partial\Omega_{\mathrm{left}}$ (i.e., no left-localized boundary solution at energy $E_0$ delocalizes into the bulk or hybridizes with the right edge during $s \in [0, 1]$; note this boundary-avoidance hypothesis is not derived from bulk invariants alone). Then:*
1. *The oriented Brouwer degree of $\mathcal{F}_{E_0}^{(s)}$ on $\Omega_{\mathrm{left}}$ is strictly independent of $s \in [0, 1]$, and therefore (with orientation sign $\sigma_0$ normalized so $\deg(\mathcal{F}_{E_0}^{(0)}, \Omega_{\mathrm{left}}, 0) = -C_{\mathrm{NL}}(w)$ or $+C_{\mathrm{NL}}(w)$ matching the left-edge chirality convention):*
   $$
   d_{\mathrm{left}}(E_0) := \sigma_0 \deg\!\big(\mathcal{F}_{E_0}^{(1)},\, \Omega_{\mathrm{left}},\, 0\big) = \sum_{([\psi], k_y) \in \Omega_{\mathrm{left}} \cap (\mathcal{F}_{E_0}^{(1)})^{-1}(0)} \sigma_0 \operatorname{sgn}\det J_{E_0}^{(1)}([\psi], k_y) = \mathrm{SF}_{\mathrm{left}}(H_{\mathrm{ref}}; E_0) = \pm C_{\mathrm{NL}}(w). \tag{3.4}
   $$
2. *In particular, if $C_{\mathrm{NL}}(w) \ne 0$, there exist at least $|C_{\mathrm{NL}}(w)|$ distinct left-localized nonlinear strip solutions at every such energy $E_0$ in the bulk gap. If moreover $\det_{\mathbb{R}} J_{\perp}^{(1)} > 0$ along the left-localized crossings, then the signed boundary spectral flow $\sum_{E(k_y)=E_0} \operatorname{sgn}(dE/dk_y)$ equals $\mathrm{SF}_{\mathrm{left}}(H_{\mathrm{ref}}; E_0)$ identically—even when $|g|w \ge t$ and $C_{\mathrm{NL}}(w) \ne C_{\mathrm{lin}}$.*

**Proof.** On the compact manifold-with-boundary $\overline{\Omega_{\mathrm{left}}}$, the gauge-fixed quotient map $\mathcal{F}_{E_0}^{(s)}$ defines a smooth homotopy of sections of an oriented vector bundle of rank $2N-1$ over the $(2N-1)$-dimensional oriented manifold $\mathcal{S} = \{[\psi] \in \mathbb{C}P^{N-1} : \mathcal{N}(\psi) = w\} \times \mathbb{S}^1$ (realized locally in charts via the $(2N+2)\times(2N+2)$ system (3.1) with $\psi_{\mathrm{ref}}$ aligned to $\psi$). Because $0 \notin \mathcal{F}_{E_0}^{(s)}(\partial\Omega_{\mathrm{left}})$ for all $s \in [0, 1]$, homotopy invariance of the Brouwer/Euler degree guarantees $\deg(\mathcal{F}_{E_0}^{(1)}, \Omega_{\mathrm{left}}, 0) = \deg(\mathcal{F}_{E_0}^{(0)}, \Omega_{\mathrm{left}}, 0)$. By Lemma 2.1(2), at $s = 0$ every simple left-edge crossing of $H_{\mathrm{ref}}(k_y)$ contributes $\sigma_0 \operatorname{sgn}(E'(k_y^*))$, whose sum is the exact linear Toeplitz spectral flow $\mathrm{SF}_{\mathrm{left}}(H_{\mathrm{ref}}; E_0)$ of $H_{\mathrm{ref}}$, which equals $-C_{\mathrm{NL}}(w)$ (for QWZ, $C_{\mathrm{NL}} = -1 \implies E_L(k_y) = +\sin k_y$ has $E'(0) = +1$). Finally, whenever $\det_{\mathbb{R}} J_\perp^{(1)} > 0$, the Schur complement factorization of $J_{E_0}^{(1)}$ preserves $\sigma_0\operatorname{sgn}\det J_{E_0}^{(1)} = \operatorname{sgn}(dE/dk_y)$. $\square$

**Heuristic Illustration 2.1 (Saturated / Bounded-Fluctuation Regime, Model I-sat).** *Intuitively, for Model I-sat with $|g_{\mathrm{sat}}| > t$, $C_{\mathrm{lin}} = 0$, and $C_{\mathrm{NL}}(\infty) \ne 0$ under normalization (N-avg) with $c w \gg 1$, we have $V_{\mathrm{NL}}^{\mathrm{sat}}(\psi(x)) \approx g_{\mathrm{sat}}\sigma_z$ throughout the core of a broad edge state while the exponential tail decays into the trivial bulk ($|u| > |u + g_{\mathrm{sat}}|$). This motivates expecting no $\partial\Omega_{\mathrm{left}}$-escape in the deeply saturated, nearly constant-mass-shift regime; no analytic escape-ruling bound is proved here, and the phenomenon is demonstrated numerically in Block 3 of `verify_all.py`.*

*(Verified in Block 3 of `verify_all.py`: Model I-sat at $u = -2.5$, $g_{\mathrm{sat}} = 1.8$, $c = 50$, $w_{\mathrm{avg}} = 1.0$, $L_x = 14$ has $C_{\mathrm{lin}} = 0$, $u_{\mathrm{bulk}} = -0.7353$, $C_{\mathrm{NL}} = -1$, Bloch gap $[-0.7353, +0.7353]$, and a smooth chiral left-edge branch spanning $E \in [-0.81391, +0.81391]$ with mid-gap crossing at $E = +0.20$: $k_y = +0.201204$, edge weight $0.9998$, $\sigma_{\min}(J_E) = 0.4000$, degree $+1$, residual $5.55\times 10^{-15}$.)*

---

## 4. Part B: Exact Failure Mechanisms of $C_{\mathrm{NL}}(w)$ at $|g|w \gtrsim t$

We establish **four rigorous failure mechanisms** showing how $C_{\mathrm{NL}}(w)$ fails at $|g|w \gtrsim t$, both in the frozen-background setting and in the self-consistent strip problem under every standard normalization.

### 4.1 Theorem 3.1 (Failure F1: State Selectivity & Swallowtail Loops in Orbital-Selective Kerr Models)

Consider **Model IIa** (Hamiltonian uniform on-site Kerr QWZ, $V_{\mathrm{NL}}^{\mathrm{IIa}} = g\,\mathrm{diag}(|\Psi_1|^2, |\Psi_2|^2)$). For a Bloch state $u(\mathbf{k})$ with $\|u(\mathbf{k})\|_2^2 = w$ and sublattice polarization $s_z(\mathbf{k}) = |u_1(\mathbf{k})|^2 - |u_2(\mathbf{k})|^2$, the effective Bloch matrix is
$$
H_{\mathrm{NL}}^{\mathrm{IIa}}(\mathbf{k}; u(\mathbf{k})) = \frac{gw}{2}I_2 + \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + m_{\mathrm{eff}}(\mathbf{k})\,\sigma_z, \qquad m_{\mathrm{eff}}(\mathbf{k}) = d_z(\mathbf{k}) + \frac{g}{2}s_z(\mathbf{k}), \tag{4.1}
$$
where $d_z(\mathbf{k}) = u + \cos k_x + \cos k_y$ and $d_\perp(\mathbf{k}) = \sqrt{\sin^2 k_x + \sin^2 k_y}$. On the lower branch ($E_- = \frac{gw}{2} - R$ with $R = \sqrt{d_\perp^2 + m_{\mathrm{eff}}^2}$), self-consistency $s_z = -w\, m_{\mathrm{eff}} / R$ gives the exact scalar equation
$$
f_{\mathbf{k}}(m) := m + \frac{gw}{2}\frac{m}{\sqrt{d_\perp(\mathbf{k})^2 + m^2}} = d_z(\mathbf{k}). \tag{4.2}
$$

**Theorem 3.1 (State-Selective Failure and Exact Swallowtail Threshold in Model IIa).**
1. *(Smoothness and exact swallowtail threshold for $g < 0$):* For $g < 0$, the lower Bloch branch $u_-(\mathbf{k})$ of Model IIa is globally smooth and isolated across $\mathbb{T}^2$ whenever
   $$|g|w < 2 \min_{\mathbf{k}: d_z(\mathbf{k})=0} d_\perp(\mathbf{k}).$$
   When $|g|w > 2\min_{d_z=0} d_\perp$, Eq. (4.2) develops three solutions ($m = 0$ and $m = \pm\sqrt{(gw/2)^2 - d_\perp^2}$) along the $d_z(\mathbf{k}) = 0$ contour—an exact **swallowtail loop bifurcation** destroying single-valuedness of the Bloch branch. For $u = -1.5$, $\min_{d_z=0} d_\perp = \sin(\pi/3) = \sqrt{3}/2$, giving exact threshold $|g|w_{\mathrm{sw}} = \sqrt{3} \approx 1.732051$.
2. *(State-selective breakdown of $C_{\mathrm{NL}}(w)$ for frozen-background probe flow):* At $u = -1.5$, $g = -1.5$, $w = 1.0$ ($|g|w = 1.5 \in (t, \sqrt{3})$), the lower Bloch branch is globally smooth and isolated (minimum direct gap $2R_{\min} = \sqrt{3} \approx 1.7321$) with **$C_{\mathrm{NL}}(1.0) = -1$**. Yet two exact Bloch states on this **same** branch induce opposite frozen-background bulk invariants:
   - At $\mathbf{k}_0 = (0,0)$: $d_z = +0.5$, $s_z = -1.0 \implies u_{\mathrm{eff}}(\mathbf{k}_0) = u + \frac{g}{2}s_z = -0.75 \in (-2, 0) \implies C_{\mathrm{eff}}(\Psi_{(0,0)}) = -1$ (gap-crossing chiral probe edge branch).
   - At $\mathbf{k}_1 = (\pi,\pi)$: $d_z = -3.5$, $s_z = +1.0 \implies u_{\mathrm{eff}}(\mathbf{k}_1) = u + \frac{g}{2}s_z = -2.25 < -2 \implies C_{\mathrm{eff}}(\Psi_{(\pi,\pi)}) = 0$ (no gap-crossing probe edge branch).

**Proof.** Differentiating Eq. (4.2) gives $f'_{\mathbf{k}}(m) = 1 + \frac{gw}{2}\frac{d_\perp^2}{(d_\perp^2 + m^2)^{3/2}}$. For $g < 0$, $f'_{\mathbf{k}}(m) > 0$ for all $m \in \mathbb{R}$ iff $|g|w / 2 < d_\perp$ at $m = 0$; on $d_z \ne 0$, monotonicity holds automatically at the branch $m\operatorname{sgn}(d_z) > 0$ where $|m| \ge |d_z| + |g|w/2 > 0$ at TRIM points ($d_\perp = 0$). On $d_z(\mathbf{k}) = 0$, $f_{\mathbf{k}}(m) = 0$ has $m = 0$ plus $m = \pm\sqrt{(gw/2)^2 - d_\perp^2}$ iff $|g|w > 2 d_\perp$. At $u = -1.5$, $d_z = 0 \iff \cos k_x + \cos k_y = 1.5$, where $\cos k_x \in [0.5, 1]$ and $\sin^2 k_x + \sin^2 k_y = 2 - \cos^2 k_x - (1.5 - \cos k_x)^2$ attains its minimum $3/4$ at $(\cos k_x, \cos k_y) = (1, 0.5)$, giving $d_{\perp,\min} = \sqrt{3}/2$. For $u = -1.5, g = -1.5, w = 1.0$, $m_{\mathrm{eff}}(\mathbf{k})$ has the same sign as $d_z(\mathbf{k})$ at all four TRIM points ($+1.25$ at $(0,0)$, $-2.25$ at $(0,\pi)/(\pi,0)$, $-4.25$ at $(\pi,\pi)$), so the Skyrmion winding number gives $C_{\mathrm{NL}}(1.0) = -1$. Evaluating $H_{\mathrm{eff}}(\mathbf{k}; \Psi_{\mathbf{k}_j}) = H_0(\mathbf{k}) + \frac{gw}{2}I_2 + \frac{g}{2}s_z(\mathbf{k}_j)\sigma_z$ gives $u_{\mathrm{eff}} = -0.75 \in (-2,0)$ at $\mathbf{k}_0 = (0,0)$ ($C_{\mathrm{eff}} = -1$) and $u_{\mathrm{eff}} = -2.25 < -2$ at $\mathbf{k}_1 = (\pi,\pi)$ ($C_{\mathrm{eff}} = 0$). $\square$

*(Verified in Block 2 of `verify_all.py`: $C_{\mathrm{NL}} = -1.000000$, max Bloch residual $1.79\times 10^{-15}$, Bott index $-1.000000$ vs $0.000000$, localizer $C^{\mathrm{L}} = -1$ vs $0$.)*

---

### 4.2 Theorem 3.2 (Failure F2: Compact-Tail Obstruction, Exponential Continuum Blow-up, and Exact Period-Doubling Cascade at $|g_{\mathrm{eff}}|w_c = t$)

**Theorem 3.2 (Exact Normalization & Lattice-Discreteness Breakdown in Models I and IIb).**
1. *(Compact-tail theorem for $\ell^2$ states):* For any local $U(1)$-equivariant nonlinearity with $V_{\mathrm{NL}}(0) = 0$, every square-summable half-plane boundary eigenstate $\psi \in \ell^2(\mathbb{Z}_{\ge 1}; \mathbb{C}^M)$ satisfies $\|\psi(x)\| \to 0$ and $\|V_{\mathrm{NL}}(\psi)(x)\| \to 0$ as $x \to \infty$. Thus $V_{\mathrm{NL}}(\psi)$ is a **compact perturbation** of $H_0^+(k_y)$, so $\sigma_{\mathrm{ess}}(H_0^+(k_y) + V_{\mathrm{NL}}(\psi)) = \sigma_{\mathrm{bulk}}^{\mathrm{lin}}(k_y)$ is always governed by $H_0$ ($C_{\mathrm{lin}}$), not by $H_{\mathrm{NL}}^{\mathrm{bulk}}(w)$ ($C_{\mathrm{NL}}(w)$). Moreover, no half-plane eigenstate at energy $E$ strictly inside the gapped bulk Bloch spectrum at cell norm $w > 0$ can converge asymptotically to a uniform bulk profile $\|\psi(x)\|^2 \to w$, since by Weyl's criterion any bounded non-decaying tail would place $E$ inside $\sigma(H_{\mathrm{eff}}^{\mathrm{bulk}}(w))$.
2. *(Exponential boundary blow-up in the continuum Dirac limit):* In Sone et al.'s continuum nonlinear Dirac model ($m > 0, \kappa < 0$, $w_c := m/|\kappa| > 0$), the left-localized mode $\phi(x)$ with strip-average intensity $w = \frac{1}{L}\int_0^L |\phi(x)|^2 dx > w_c$ solves $\partial_x |\phi|^2 = 2|\kappa||\phi|^2(w_c - |\phi|^2)$, whose bulk tail relaxes to the *gap-closing* background $w_c$ ($m + \kappa w_c = 0$) while its boundary intensity diverges **exponentially** with strip width $L$:
   $$
   |\phi(0)|^2 = w_c\,\frac{e^{2|\kappa|(w - w_c)L} - e^{-2mL}}{1 - e^{-2mL}} \sim w_c\, e^{2|\kappa|(w - w_c)L} \qquad (L \to \infty). \tag{4.3}
   $$
3. *(Exact 1D discrete cubic map and period-doubling cascade on the 2D lattice at $|g_{\mathrm{eff}}|w_c = t$):* On the 2D lattice half-plane $x \ge 1$ in **both** Model I ($g_{\mathrm{eff}} = g$) and Hamiltonian Model IIb ($g_{\mathrm{eff}} = g/2$), the spinor $\chi_+ = \frac{1}{\sqrt{2}}(1, i)^T$ satisfies $T_- \chi_+ = 0$, $T_+ \chi_+ = \chi_-$, $\sigma_z \chi_+ = \chi_-$, $\sigma_y \chi_+ = +\chi_+$, and $|\chi_{+,1}|^2 = |\chi_{+,2}|^2 = \frac{1}{2}$. Hence $\psi(x) = a_x \chi_+$ ($a_x \in \mathbb{R}$) is an **exact** stationary solution of the full 2D lattice NLEP with exact dispersion $E(k_y) = +\sin k_y$ if and only if $y_x := a_x^2 \ge 0$ satisfies the exact 1D discrete cubic map
   $$
   a_{x+1} = -\big(\mu(k_y) + g_{\mathrm{eff}} a_x^2\big) a_x, \qquad y_{x+1} = F(y_x) := \big(\mu(k_y) + g_{\mathrm{eff}} y_x\big)^2 y_x, \tag{4.4}
   $$
   where $\mu(k_y) := u + \cos k_y$ (with hopping $t = 1$). In the linearly trivial regime $|\mu| > 1$ with $g_{\mathrm{eff}}\mu < 0$ (say $\mu < -1, g_{\mathrm{eff}} > 0$), the vacuum $y = 0$ is repelling ($F'(0) = \mu^2 > 1$), while the critical gap-closing bulk fixed point $y_- = w_c(k_y) := (|\mu| - 1)/g_{\mathrm{eff}}$ has exact multiplier $F'(y_-) = 3 - 2|\mu|$:
   - For $1 < |\mu| < 2$ (i.e., $0 < g_{\mathrm{eff}} w_c < t = 1$): $y_-$ is linearly stable ($|F'(y_-)| < 1$), supporting continuum-Dirac-like edge profiles $y_x \to w_c$.
   - **At $|\mu| = 2$ (precisely $g_{\mathrm{eff}} w_c = t = 1$):** $F'(y_-) = -1$—an **exact period-doubling (flip) bifurcation** destroys the uniform-tail edge solution right at the hopping energy scale!
   - For $2 < |\mu| < \sqrt{5}$ (i.e., $t < g_{\mathrm{eff}} w_c < (\sqrt{5}-1)t$): $y_-$ bifurcates into a stable **period-2 dimerized cycle** $(y_A, y_B)$ with exact closed-form amplitudes and multiplier
     $$
     s_{A,B} = \frac{\mu \pm \sqrt{\mu^2 - 4}}{2}, \qquad y_{A,B} = \frac{s_{A,B} - \mu}{g_{\mathrm{eff}}} = \frac{|\mu| \pm \sqrt{\mu^2 - 4}}{2 g_{\mathrm{eff}}}, \qquad (F^2)'(y_A) = 9 - 2\mu^2 \in (-1, 1). \tag{4.5}
     $$
     Moreover, $(a_A, a_B)$ defines an **exact period-2 non-Bloch bulk eigenstate** on a periodic torus at $E(0) = 0$ with average cell norm $\bar{w} = \frac{y_A+y_B}{2} = \frac{|\mu|}{2 g_{\mathrm{eff}}}$, sitting strictly inside the gapped $C_{\mathrm{NL}}(\bar{w}) = 0$ Bloch gap (since $u + g_{\mathrm{eff}}\bar{w} = \mu - 1 + |\mu|/2 = -1 - |\mu|/2 < -2$)!
   - At $|\mu| = \sqrt{5}$: exact second period-doubling $(F^2)' = -1$ into period-4, continuing via Feigenbaum cascade to spatial chaos; and for $|\mu| > \frac{3\sqrt{3}}{2}$ ($g_{\mathrm{eff}} w_c > (\frac{3\sqrt{3}}{2}-1)t \approx 1.598 t$), the local maximum $\max_{y\in[0,|\mu|/g_{\mathrm{eff}}]} F(y) = \frac{4|\mu|^3}{27 g_{\mathrm{eff}}}$ exceeds $|\mu|/g_{\mathrm{eff}}$, generating an infinite binary tree of **exact finite-width compactly supported edge modes** ($F^n(y_1) = 0$, $y_x \equiv 0$ for $x > n$) while generic orbits escape to $+\infty$.

**Proof.**
(1) Immediate from $\|\psi(x)\| \to 0$, continuity of $V_{\mathrm{NL}}$ at $0$, and Weyl's essential spectrum theorem.
(2) Integrating $\frac{dy}{y(w_c - y)} = 2|\kappa|\,dx$ for $y(0) > w_c$ gives $y(x) = w_c / (1 - \alpha e^{-2mx})$ with $\alpha = 1 - w_c/y(0) \in (0, 1)$. Integrating over $[0, L]$ yields $L w = L w_c + \frac{1}{2|\kappa|}\ln\frac{1 - \alpha e^{-2mL}}{1 - \alpha}$; solving for $y(0) = w_c/(1 - \alpha)$ yields Eq. (4.3) identically.
(3) Substituting $\psi(x) = a_x\chi_+$ into Eq. (2.4) with $V_{\mathrm{NL}}(\psi(x))\chi_+ = g_{\mathrm{eff}} a_x^2 \sigma_z \chi_+ = g_{\mathrm{eff}} a_x^2 \chi_-$ (exact in both Model I with $g_{\mathrm{eff}} = g$ and Model IIb with $g_{\mathrm{eff}} = g/2$ since $|\chi_{+,1}|^2 = |\chi_{+,2}|^2$) gives $(H_{\mathrm{NL}}\psi)(x) = [(\mu + g_{\mathrm{eff}} a_x^2) a_x + a_{x+1}]\chi_- + (\sin k_y) a_x\chi_+$, establishing Eq. (4.4). For $F(y) = (\mu + g_{\mathrm{eff}} y)^2 y$, $F'(y) = (\mu + g_{\mathrm{eff}} y)(\mu + 3g_{\mathrm{eff}} y)$. At $y_- = (-\mu - 1)/g_{\mathrm{eff}}$ (so $\mu + g_{\mathrm{eff}} y_- = -1$), $F'(y_-) = (-1)(-2\mu - 3) = 3 + 2\mu = 3 - 2|\mu|$. For a period-2 orbit $y_B = s_A^2 y_A$, $y_A = s_B^2 y_B$ with $s_A = \mu + g_{\mathrm{eff}} y_A$, $s_B = \mu + g_{\mathrm{eff}} y_B$, we have $s_A^2 s_B^2 = 1$; taking the branch $s_A s_B = +1$ bifurcating from $s = -1$ gives $s_A^{-1} - \mu = s_A^2(s_A - \mu) \iff (s_A^2 - 1)(s_A^2 - \mu s_A + 1) = 0$, yielding $s_{A,B} = (\mu \pm \sqrt{\mu^2 - 4})/2$. Using $s_A + s_B = \mu$ and $s_A s_B = 1$,
$$(F^2)'(y_A) = s_A(3 s_A - 2\mu)\,s_B(3 s_B - 2\mu) = 9 s_A s_B - 6\mu(s_A + s_B) + 4\mu^2 = 9 - 2\mu^2,$$
which hits $-1$ at $|\mu| = \sqrt{5}$. Finally, the unique positive critical point of $F$ on $(0, |\mu|/g_{\mathrm{eff}})$ is $y_{\mathrm{crit}} = |\mu|/(3 g_{\mathrm{eff}})$ with $F(y_{\mathrm{crit}}) = \frac{4|\mu|^3}{27 g_{\mathrm{eff}}} \ge |\mu|/g_{\mathrm{eff}} \iff |\mu| \ge \frac{3\sqrt{3}}{2}$, producing exact 2-site pre-images $F(y_1) = |\mu|/g_{\mathrm{eff}} \implies F^2(y_1) = 0$. $\square$

*(Verified to $\le 2.8\times 10^{-15}$ in Block 4 of `verify_all.py` for both Model I and Hamiltonian Model IIb!)*

---

### 4.3 Numerical Finding 3.3 (Failure F3: Self-Trapping False Positive — $C_{\mathrm{NL}}(w) = C_{\mathrm{lin}} = 0$ with Persistent Chiral Boundary Flow)

**Numerical Finding 3.3 (Self-Induced Nonlinear Edge State Over a Linearly Trivial Bulk, $L_x = 14, 20, 26$; $g w_{\mathrm{avg}} < t$).** *In Model I on a strip of width $L_x = 14$ with $u = -2.5$, $g = +1.0$, and fixed total norm $W = 2.5$ (strip-average cell norm $w_{\mathrm{avg}} = W/L_x = 0.1786$, so $g w_{\mathrm{avg}} < t = 1$ and $u + g w_{\mathrm{avg}} = -2.3214 < -2$):*
1. *Both the linear and nonlinear bulk Chern numbers vanish: $C_{\mathrm{lin}} = C_{\mathrm{NL}}(w_{\mathrm{avg}}) = 0$, with linear bulk gap $[-0.5, +0.5]$.*
2. *Nevertheless, high-precision continuation finds an exact left-edge localized chiral boundary branch $(\psi(k_y), E(k_y))$ crossing the **entire** bulk gap $[-0.5, +0.5]$ (spanning $E \in [-0.9258, +0.9258]$) with nondegenerate real-linear Fréchet Jacobian ($\sigma_{\min}(J_E) = 0.3239$ at $E = +0.25$, edge weight $\mathcal{W}_{\mathrm{left}}(x \le 2) = 0.8644$, residual $4.63\times 10^{-16}$) and nonzero oriented boundary degree $|d_{\mathrm{left}}(E)| = 1$.*
3. *This gap-crossing branch is a **self-induced nonlinear edge state over a linearly trivial bulk** ($u_{\mathrm{eff}}(x=1) = -0.6271 \in (-2, 0)$ vs. bulk $u_{\mathrm{eff}} = -2.4949 < -2$), persisting under $10/10$ random $U(1)$-equivariant perturbations (Theorem 4B, Block 8) and at $E = 0$ under disorder $\epsilon = 0.05$ (Block 5), with $u_{\mathrm{eff}}(1) = -0.6271$ unchanged as strip width increases ($L_x = 20$: $w_{\mathrm{avg}} = 0.1250$, $\sigma_{\min} = 0.2974$, $\mathrm{sgn}=+1$, residual $6.35\times 10^{-16}$; $L_x = 26$: $w_{\mathrm{avg}} = 0.0962$, $\sigma_{\min} = 0.2853$, $\mathrm{sgn}=+1$, residual $9.03\times 10^{-16}$).*

**Scope and prior literature.** Because fixed total norm $W = 2.5$ keeps $g w_{\mathrm{avg}} = 0.18, 0.125, 0.096 < t$ and leaves the bulk mass essentially at its linear value ($u_{\mathrm{eff}} \approx -2.49$), this example does **not** probe the bulk strong-nonlinearity regime $|g|w \gtrsim t$ and is **not** claimed as a counterexample to necessity of $C_{\mathrm{NL}}(w)$ at $|g|w \gtrsim t$. The underlying mechanism—a self-induced localized edge state supported by local nonlinearity above a linearly trivial bulk—was established earlier by D. Leykam and Y. D. Chong, *Edge Solitons in Nonlinear Photonic Topological Insulators*, Phys. Rev. Lett. **117**, 143901 (2016) (`arXiv:1605.09501`), and L. J. Maczewsky *et al.*, *Nonlinearity-induced photonic topological insulator*, Science **370**, 701–704 (2020) (DOI: `10.1126/science.abd2033`).

---

### 4.4 Numerical Finding 3.4 (Failure F4: Coexisting Bulk Solitons and Homoclinic-Snaking Degree Escape in Model IIa)

**Numerical Finding 3.4 (Coexisting Bulk Soliton Escape Channel & Fold Termination of Boundary Spectral Flow, $L_x = 14, 20$).** *Consider Hamiltonian uniform Kerr QWZ (Model IIa) at $u = -1.0$, $g = -1.5$, fixed total norm $W = 1.2$ on strips of width $L_x = 14$ and $L_x = 20$ (where $C_{\mathrm{lin}} = -1$ with linear bulk gap $[-1, +1]$, and $C_{\mathrm{NL}}(w) = -1$ for all $w \in [0, 4/3)$ since $\min_{d_z=0} d_\perp = 1.0 > |g|w/2$). Numerics show:*
1. *At $|g|w \gtrsim t$, Model IIa admits coexisting exponentially localized bulk solitons inside the bulk gap (verified on a $12\times 12$ torus at $E_{\mathrm{sol}} = 0.0$ in Block 7 to residual $5.58\times 10^{-16}$).*
2. *Tracing the nonlinear continuation of the linear chiral left-edge branch via adaptive pseudo-arclength continuation (Block 6 of `verify_all.py`) finds at $L_x = 14$:*
   - *A clean left-edge crossing at $E = 0.0$ ($k_y = +1.02792$, $\sigma_{\min} = 0.4188$, degree $+1$);*
   - *An **in-gap double energy-level fold (S-curve)** at $E \in [+0.41641, +0.41720]$ (edge weight $> 0.988$) with three distinct crossings at $E = +0.41680$ carrying signs $(+1, -1, +1)$ (net degree $+1$, verifying degree conservation across internal folds);*
   - *An **in-gap momentum fold ($k_y$-fold)** at $k_y = +3.38453$, $E = +0.59204$ (edge weight $0.9671$);*
   - ***Homoclinic-snaking detachment across $\partial\Omega_{\mathrm{left}}$ into a coexisting in-gap bulk soliton** around $E = +0.86876 < +1.0$ (left-edge weight plunging $0.967 \to 0.183 \to 0.000$), with global maximum energy $E_{\max} = +0.88205 < +1.0$.*
   - ***Persistence as $L_x$ grows ($L_x = 20$, $303$ arclength steps):** global $E_{\max} = +0.88697 < +1.0$, S-curve at $E = +0.41680$ with 3 crossings $(+1,-1,+1)$, $k_y$-fold at $E = +0.59205$, and snaking detachment at $E = +0.87175$ ($\mathrm{ef}: 0.1844 \to 0.0000$).*
3. *Consequently, for energies $E \in (+0.89, +1.00)$ strictly inside the bulk gap $[-1, +1]$, the **traced continuation branch does not reach these energies** (detaching via homoclinic snaking around $E \approx +0.87$, with $E_{\max} \approx +0.882$–$0.887 < +1.0$) despite $C_{\mathrm{lin}} = C_{\mathrm{NL}}(w) = -1$. Note carefully that $d_{\mathrm{left}}(E)$ is a degree summed over **all** solutions in $\Omega_{\mathrm{left}}$; since we follow a single continuation branch without enumerating all left-localized solutions or computing the total degree on $(0.89, 1.00)$, we do **not** claim $d_{\mathrm{left}}(E) = 0$ rigorously on $(0.89, 1.00)$.*

---

## 5. Part C: Real-Space Criteria Relating Bulk States to Persistent Boundary Branches

Because momentum-space Bloch invariants cannot detect spatial inhomogeneities, disorder, localized bulk solitons, or nonlinear fold bifurcations, we formulate **two complementary real-space criteria**—one for the frozen-background (probe) problem and one for self-consistent nonlinear boundary branches.

### 5.1 Theorem 4A (Real-Space Spectral-Localizer Collar Criterion with Nonlinear Back-Action Bound)

For any finite or disordered 2D lattice $\Omega$ with position operators $(X, Y)$ and any specified stationary bulk state $\Psi_{\mathrm{bg}}$ (Bloch, disordered, or containing isolated bulk solitons at cores $\mathcal{S}_{\mathrm{sol}}$), form the self-consistent operator $H_{\mathrm{eff}} := H_{\mathrm{NL}}(\Psi_{\mathrm{bg}})$ and its class-A spectral localizer [Loring, Ann. Phys. 356, 383 (2015); Loring–Schulz-Baldes, J. Noncommut. Geom. 14, 1 (2020); Wong–Loring–Cerjan, PRB 108, 195142 (2023)] at $(x, y, E)$ with scale parameter $\kappa > 0$:
$$
L_{(x,y,E)}^\kappa(H_{\mathrm{eff}}) := \begin{pmatrix}
H_{\mathrm{eff}} - E I & \kappa\big((X - x I) - i(Y - y I)\big) \\
\kappa\big((X - x I) + i(Y - y I)\big) & -(H_{\mathrm{eff}} - E I)
\end{pmatrix}, \tag{5.1}
$$
with localizer gap $\mu_\kappa(x,y,E) := \sigma_{\min}(L_{(x,y,E)}^\kappa(H_{\mathrm{eff}}))$ and local Chern index $C^{\mathrm{L}}_{(x,y,E)}(H_{\mathrm{eff}}) := \frac{1}{2}\operatorname{sig}(L_{(x,y,E)}^\kappa(H_{\mathrm{eff}})) \in \mathbb{Z}$.

**Theorem 4A (Soliton-Filtering Real-Space Bulk–Boundary Criterion and Quantitative Back-Action Protection).** *Suppose there exists a connected bulk collar $\mathcal{A}_{\mathrm{bulk}} \subset \Omega$ surrounding the interior (avoiding isolated soliton cores $\mathcal{S}_{\mathrm{sol}}$ and the outer boundary $\partial\Omega$) and an energy interval $[E_-, E_+]$ such that for all $(x,y) \in \mathcal{A}_{\mathrm{bulk}}$ and $E \in [E_-, E_+]$:*
$$
\mu_\kappa(x, y, E) \ge \mu_0 > 0 \qquad \text{and} \qquad C^{\mathrm{RS}}_{\mathrm{bulk}}(\Psi_{\mathrm{bg}}; E) := C^{\mathrm{L}}_{(x,y,E)}(H_{\mathrm{eff}}) = \nu \ne 0. \tag{5.2}
$$
*Then:*
1. *(Exact soliton filtering and boundary spectral flow):* Even if an isolated bulk soliton in $\mathcal{S}_{\mathrm{sol}}$ places an exact eigenvalue at $E \in [E_-, E_+]$ (making the global bulk spectral gap identically $0$), along every path $\gamma$ from $\mathcal{A}_{\mathrm{bulk}}$ to the exterior vacuum (where $C^{\mathrm{L}} = 0$), $s \mapsto L^\kappa_{(\gamma(s), E)}(H_{\mathrm{eff}})$ has net spectral flow $-2\nu$, forcing at least $|\nu|$ zero-crossings $\mu_\kappa = 0$ localized on $\partial\Omega$ for every $E \in [E_-, E_+]$. On a disordered finite cylinder with threaded flux $\theta \in [0, 2\pi)$, the exact outer-boundary probe spectral flow across $E$ equals $|\nu|$.
2. *(Quantitative back-action stability—closing the perturbation-existence gap in Wong–Loring–Cerjan 2023):* Consider an arbitrary allowed $U(1)$-equivariant perturbation $H_{\mathrm{NL}} \mapsto H_{\mathrm{NL}} + \epsilon\,\delta H$. Assume $\Psi_{\mathrm{bg}}(0)$ is Fréchet-nondegenerate with inverse Fréchet norm $\Gamma_{\mathrm{bg}} := \|(D\mathcal{F}_{\mathrm{bg}})^{-1}\| < \infty$, and $V_{\mathrm{NL}}$ has local Lipschitz constant $L_V$ in a ball $B_r(\Psi_{\mathrm{bg}}(0))$ where $D\mathcal{F}_{\mathrm{bg}}$ has Lipschitz constant $L_2$. Whenever $\epsilon > 0$ satisfies both the Kantorovich existence condition $2\Gamma_{\mathrm{bg}}^2 L_2 \epsilon \|\delta H \Psi_{\mathrm{bg}}(0)\| < 1$ (guaranteeing existence of a unique perturbed state $\Psi_{\mathrm{bg}}(\epsilon)$ with $\|\Psi_{\mathrm{bg}}(\epsilon) - \Psi_{\mathrm{bg}}(0)\| \le 2\Gamma_{\mathrm{bg}}\epsilon \|\delta H \Psi_{\mathrm{bg}}(0)\|$) and the spectral-localizer gap bound
   $$
   \epsilon\Big(\|\delta H\| + 2 L_V \Gamma_{\mathrm{bg}}\,\|\delta H\,\Psi_{\mathrm{bg}}(0)\|\Big) < \mu_0, \tag{5.3}
   $$
   the perturbed self-consistent operator $H_{\mathrm{eff}}(\epsilon) = H_{\mathrm{NL}}(\Psi_{\mathrm{bg}}(\epsilon)) + \epsilon\,\delta H$ satisfies $\|\Delta H_{\mathrm{eff}}(\epsilon)\| < \mu_0$. By Weyl's perturbation theorem applied to $L^\kappa$, $\mu_\kappa(\mathcal{A}_{\mathrm{bulk}}, E; \epsilon) > 0$, $C^{\mathrm{RS}}_{\mathrm{bulk}}(\Psi_{\mathrm{bg}}(\epsilon); E) = \nu$ is strictly conserved, and the boundary spectral flow persists.

**Proof.** Part (1) follows from continuity of the eigenvalues of the Hermitian family $s \mapsto L^\kappa_{(\gamma(s), E)}(H_{\mathrm{eff}})$: changing $\frac{1}{2}\operatorname{sig}(L^\kappa)$ from $\nu$ to $0$ requires at least $|\nu|$ eigenvalues to cross $0$, and since $\mu_\kappa > 0$ on $\mathcal{A}_{\mathrm{bulk}}$ and in the exterior vacuum, every zero crossing is spatially pinned to the boundary zone between $\mathcal{A}_{\mathrm{bulk}}$ and the vacuum. For part (2), the Banach/Newton–Kantorovich theorem applied to the gauge-fixed bulk NLEP $\mathcal{F}_{\mathrm{bg}}(\Psi, \epsilon) = 0$ yields existence and uniqueness of $\Psi_{\mathrm{bg}}(\epsilon)$ with $\|\Psi_{\mathrm{bg}}(\epsilon) - \Psi_{\mathrm{bg}}(0)\| \le \frac{1 - \sqrt{1 - 2h}}{h}\Gamma_{\mathrm{bg}}\epsilon\|\delta H\Psi_{\mathrm{bg}}(0)\| \le 2\Gamma_{\mathrm{bg}}\epsilon\|\delta H\Psi_{\mathrm{bg}}(0)\|$ whenever $h := \Gamma_{\mathrm{bg}}^2 L_2 \epsilon\|\delta H\Psi_{\mathrm{bg}}(0)\| < 1/2$. Then
$$
\|L^\kappa(H_{\mathrm{eff}}(\epsilon)) - L^\kappa(H_{\mathrm{eff}}(0))\| = \|H_{\mathrm{eff}}(\epsilon) - H_{\mathrm{eff}}(0)\| \le \epsilon\|\delta H\| + L_V\|\Psi_{\mathrm{bg}}(\epsilon) - \Psi_{\mathrm{bg}}(0)\| < \mu_0.
$$
By Weyl's inequality, no eigenvalue of $L^\kappa_{(x,y,E)}$ can cross $0$ on $\mathcal{A}_{\mathrm{bulk}}$, keeping $\operatorname{sig}(L^\kappa)$ constant. $\square$

*(Verified in Block 7 of `verify_all.py`: An exact $12\times 12$ 2D bulk gap soliton of Model IIa at $E = 0.0$ closes the PBC global gap to $8.15\times 10^{-16}$, yet on the bulk collar $C^{\mathrm{L}} = -1$ with $\mu_\kappa \ge 0.2150$ clean / $0.2100$ disordered, $C^{\mathrm{L}}(\text{core}) = 0$, disordered cylinder flux spectral flow is exact $\mathrm{SF} = +1$, and the nonlinear back-action bound holds with $\|\Delta H_{\mathrm{eff}}\| = 0.0010 < \mu_{\mathrm{collar}} = 0.2150$.)*

---

### 5.2 Theorem 4B (Coupled Real-Space Sufficiency and Codimension-1 Fold Obstruction Criterion)

For **fully self-consistent** nonlinear boundary branches $(\psi(\theta), E(\theta))$ on a strip or finite disordered cylinder with threaded flux $\theta \in \mathbb{S}^1$ (where $\theta = k_y$ on a translation-invariant strip) and normalization $\mathcal{N}(\psi) = w$, Numerical Finding 3.3 illustrates a self-induced edge state over a linearly trivial bulk (fixed total norm $W = 2.5$, so $g w_{\mathrm{avg}} < t$; it does **not** show $C_{\mathrm{NL}}(w)$ failing necessity at bulk $|g|w \gtrsim t$, following Leykam–Chong 2016 and Maczewsky *et al.* 2020), while Numerical Finding 3.4 illustrates that the **traced** chiral edge branch in Model IIa detaches into a coexisting bulk soliton via homoclinic snaking before reaching $E \in (0.89, 1.00)$—suggesting caution rather than proving insufficiency of $C_{\mathrm{NL}}(w)$ (since the full degree $d_{\mathrm{left}}(E)$ over all solutions in $\Omega_{\mathrm{left}}$ is not enumerated).

A natural real-space criterion characterizing gap-crossing boundary branches that **persist under all sufficiently small allowed $U(1)$-equivariant perturbations** $H_{\mathrm{NL}}(\theta;\psi) \mapsto H_{\mathrm{NL}}(\theta;\psi) + \epsilon\,\delta H(\theta;\psi)$ is therefore formulated directly as a **coupled real-space degree and Fréchet-transversality condition** on the gauge-fixed map $\mathcal{F}_E$ of Eq. (3.1) (with $k_y$ replaced by boundary flux $\theta \in \mathbb{S}^1$ in the disordered finite-cylinder setting):

**Theorem 4B (Real-Space Persistence Sufficiency and Codimension-1 Fold Obstruction for Self-Consistent Boundary Branches).** *Let $\Gamma = \{([\psi(\theta)], E(\theta)) : \theta \in [\theta_-, \theta_+]\}$ be a compact boundary-localized solution curve inside $\Omega_{\mathrm{edge}}$ crossing an energy interval $[E_-, E_+]$, and let $J_E([\psi], \theta) := D_{([\psi],\mu,\theta)} \mathcal{F}_E$ be its square $(2N+2)\times(2N+2)$ real-linear fixed-energy Fréchet Jacobian.*
1. *(Sufficient local persistence via uniform Fréchet transversality):* Suppose $J_E$ is invertible along $\Gamma$ with uniform bound $\sigma_{\min}(J_E) \ge \gamma_{\mathrm{NL}} > 0$ for all $E \in [E_-, E_+]$, and $D\mathcal{F}_E$ has Lipschitz constant $L_2$ on a tubular neighborhood of $\Gamma$. Then for every allowed $U(1)$-equivariant perturbation $\epsilon\,\delta H$ (linear disorder and/or nonlinear Kerr perturbation) satisfying
   $$
   |\epsilon| < \epsilon_* := \frac{\gamma_{\mathrm{NL}}^2}{2 L_2 M_\delta} \qquad \text{with } M_\delta := \sup_{\Gamma} \|\delta H(\psi)\psi\|, \tag{5.4}
   $$
   there exists a **unique** smooth perturbed gap-crossing boundary branch $\Gamma_\epsilon \subset \Omega_{\mathrm{edge}}$ crossing $[E_-, E_+]$ with linear displacement scaling $\|z_\epsilon(E) - z_0(E)\| \le 2|\epsilon| M_\delta / \gamma_{\mathrm{NL}}$.
2. *(Sufficient global topological persistence across internal folds via real-space oriented Brouwer degree):* Even if $\Gamma$ contains internal energy-level or flux folds where $\sigma_{\min}(J_E)$ vanishes at isolated energies, if $\partial\Omega_{\mathrm{edge}}$ remains solution-free at $E \in [E_-, E_+]$ and the **real-space oriented boundary degree** is nonzero,
   $$
   d_{\mathrm{edge}}(E) := \sigma_0 \deg\!\big(\mathcal{F}_E,\, \Omega_{\mathrm{edge}},\, 0\big) = \sum_{([\psi],\theta) \in \Omega_{\mathrm{edge}} \cap \mathcal{F}_E^{-1}(0)} \sigma_0 \operatorname{sgn}\det J_E([\psi], \theta) \ne 0, \tag{5.5}
   $$
   then **at least $|d_{\mathrm{edge}}(E)|$ boundary-localized crossings persist** at $E$ under every sufficiently small $U(1)$-equivariant perturbation (bounded by the minimal residual $\inf_{\partial\Omega_{\mathrm{edge}}} \|\mathcal{F}_E\| > 0$). Furthermore:
   - Whenever $\Gamma$ is homotopy-connected in $\Omega_{\mathrm{edge}}$ to the bulk-shifted reference operator (Theorem 2), this real-space degree is fixed directly by the bulk localizer index: $d_{\mathrm{edge}}(E) = \pm C_{\mathrm{bulk}}^{\mathrm{RS}}(\Psi_{\mathrm{bg}}; E)$.
   - When $C_{\mathrm{bulk}}^{\mathrm{RS}} = 0$ (Numerical Finding 3.3), $d_{\mathrm{edge}}(E) \ne 0$ can still be sourced by a self-induced topological boundary layer whose local effective mass enters the nontrivial phase ($u_{\mathrm{eff}}(x=1) \in (-2,0)$).
3. *(Codimension-1 fold instability—not a general necessity proof beyond nondegenerate folds):* Conversely, if a crossing occurs at a nondegenerate energy-level fold ($dE/ds = 0$, $\ker J_E = \mathrm{span}\{v\} \ne \{0\}$, $d^2 E / ds^2 \ne 0$) where two branches of opposite degree $+1$ and $-1$ coalesce (total local degree $0$), then an arbitrarily small allowed shift $\delta H = \pm \epsilon I$ pushes the fold past $E$, **destroying** both crossings and opening a gap in the boundary branch. *(Whether higher-codimension / degenerate $d_{\mathrm{edge}} = 0$ crossings can persist under constrained perturbation classes is not settled by this argument.)*

**Proof.**
(1) At each $E \in [E_-, E_+]$, apply the Newton–Kantorovich theorem to $\mathcal{F}_E(z; \epsilon) = \mathcal{F}_E(z; 0) + \epsilon\,\mathcal{P}(z)$ around $z_0(E)$: since $\|J_E(z_0)^{-1}\| = \sigma_{\min}(J_E)^{-1} \le \gamma_{\mathrm{NL}}^{-1}$ and $\|\mathcal{F}_E(z_0; \epsilon)\| \le |\epsilon| M_\delta$, the Kantorovich parameter $h = \gamma_{\mathrm{NL}}^{-2} L_2 |\epsilon| M_\delta < 1/2$ holds for all $|\epsilon| < \epsilon_*$, guaranteeing a unique zero $z_\epsilon(E)$ inside the ball of radius $2|\epsilon| M_\delta / \gamma_{\mathrm{NL}}$, smooth in $E$ by the implicit function theorem.
(2) Let $m_{\partial} := \inf_{z \in \partial\Omega_{\mathrm{edge}}} \|\mathcal{F}_E(z; 0)\| > 0$ (by compactness of $\partial\Omega_{\mathrm{edge}}$). For any perturbation with $\sup_{\partial\Omega_{\mathrm{edge}}} \|\epsilon\,\mathcal{P}\| < m_{\partial}$, the linear homotopy $(1-t)\mathcal{F}_E(\cdot; 0) + t\mathcal{F}_E(\cdot; \epsilon)$ has no zeros on $\partial\Omega_{\mathrm{edge}}$, so $\deg(\mathcal{F}_E(\cdot; \epsilon), \Omega_{\mathrm{edge}}, 0) = \deg(\mathcal{F}_E(\cdot; 0), \Omega_{\mathrm{edge}}, 0) \ne 0$, forcing at least one (and generically at least $|d_{\mathrm{edge}}(E)|$) zeros inside $\Omega_{\mathrm{edge}}$.
(3) Near a quadratic energy-level fold $E(s) = E_{\mathrm{fold}} - c(s - s_0)^2 + O((s - s_0)^3)$ ($c > 0$), adding the allowed $U(1)$-equivariant shift $\delta H = -\epsilon I$ ($\epsilon > 0$) translates the spectrum rigidly by $E_\epsilon(s) = E(s) - \epsilon$, whose maximum is $E_{\mathrm{fold}} - \epsilon < E_{\mathrm{fold}}$, eliminating all solutions at energies in $(E_{\mathrm{fold}} - \epsilon, E_{\mathrm{fold}}]$. $\square$

*(Verified in Blocks 6 and 8 of `verify_all.py`: (i) in Block 6, the Model IIa fold pair $(+1,-1)$ at $E \approx +0.41720$ is annihilated by $\delta H = -0.002\,I$, reducing 3 crossings to 1 while conserving net degree $+1$; (ii) in Block 8, 10/10 random linear+Kerr perturbations on both bulk-driven Model I-sat and self-induced Model I False Positive persist to $\le 3.6\times 10^{-14}$ with exact linear displacement ratio $\|\Delta z(\epsilon)\| / \|\Delta z(\epsilon/2)\| = 1.9998$ and $2.0028$, matching $2.0$.)*

---

## 6. Summary of Independent Numerical Verification (`verify_all.py`)

All results above were independently verified on a clean remote Python 3.12 scientific environment under `python3 -I -W error verify_all.py` (exact output recorded in `verification_output.txt`):

| Block | Theorem / Claim Verified | Key Parameters | Quantitative Result & Residual |
| :---: | :--- | :--- | :--- |
| **1** | Analytic real-linear Fréchet Jacobians (Models I, IIb, IIa, I-sat) | $L_x = 4$, random state | Max finite-difference error $1.17\times 10^{-8}$ – $4.87\times 10^{-8}$ |
| **2** | Theorem 1 & Theorem 3.1 (Failure F1: Model IIa state selectivity + swallowtail) | $u=-1.5, g=-1.5, w=1.0$ | $C_{\mathrm{NL}} = -1.000000$ (res $1.79\times 10^{-15}$); $\mathbf{k}_0=(0,0) \Rightarrow \text{Bott}=-1, C^{\mathrm{L}}=-1$; $\mathbf{k}_1=(\pi,\pi) \Rightarrow \text{Bott}=0, C^{\mathrm{L}}=0$; swallowtail $|g|w_{\mathrm{sw}} = \sqrt{3}$ exact |
| **3** | Theorem 2 & Heuristic Illustration 2.1 (Model I-sat strong-nonlinearity recovery) | $u=-2.5, g_{\mathrm{sat}}=1.8 > t, c=50, w_{\mathrm{avg}}=1$ | $C_{\mathrm{lin}}=0, C_{\mathrm{NL}}=-1$; branch spans $E \in [-0.8139, +0.8139]$ across Bloch gap $[-0.7353,+0.7353]$; $E=+0.20$: $\sigma_{\min}=0.4000$, deg $+1$, res $5.55\times 10^{-15}$ |
| **4** | Theorem 3.2 (Failure F2: exact cubic map, flip at $|g_{\mathrm{eff}}|w_c = t$, period-2 bulk state, 2-site compact edge mode) | Models I & IIb, $L_x=40$, $|\mu|\in\{1.6, 2.0, 2.2, 2.7\}$ | Uniform tail err $0.00$ (res $9.61\times 10^{-16}$); flip $F'=-1.00$ at $|\mu|=2$; period-2 $(1.558258, 0.641742)$ strip res $1.33\times 10^{-15}$ & PBC in-gap bulk state res $2.83\times 10^{-15}$; 2-site compact mode res $7.85\times 10^{-17}$ |
| **5** | Numerical Finding 3.3 (Model I self-induced edge state over linearly trivial bulk, $L_x=14,20,26$, $g w_{\mathrm{avg}} < t$) | $u=-2.5, g=1.0, W=2.5, L_x\in\{14,20,26\}$ | $C_{\mathrm{lin}}=C_{\mathrm{NL}}(w_{\mathrm{avg}})=0$, bulk $u_{\mathrm{eff}}\approx -2.49$, branch spans $[-0.9258,+0.9258]$ across $[-0.5,+0.5]$; $E=+0.25$: $\sigma_{\min}=0.3239$ ($L_x=14$) $\to 0.2974$ ($20$) $\to 0.2853$ ($26$), deg $+1$, $u_{\mathrm{eff}}(1)=-0.6271$, res $\le 9.03\times 10^{-16}$ |
| **6** | Numerical Finding 3.4 & Theorem 4B (Failure F4: Model IIa folds & snaking detachment, $L_x=14,20$) | $u=-1.0, g=-1.5, W=1.2, L_x\in\{14,20\}$ | $C_{\mathrm{lin}}=C_{\mathrm{NL}}=-1$, traced branch has $E_{\max} = +0.88205$ ($L_x=14$) / $+0.88697$ ($L_x=20$) $< +1.0$ (does not reach $(0.89, 1.00)$; full $d_{\mathrm{left}}$ not computed); S-curve at $E=+0.41680$ has 3 crossings $(+1,-1,+1)$ (annihilated by $-0.002I$); snaking detachment $\mathrm{ef}\to 0$ at $E=0.8688$ ($14$) / $0.8718$ ($20$) |
| **7** | Theorem 4A (Real-space localizer collar filtering exact 2D bulk soliton + back-action bound) | $12\times 12$ Model IIa, $u=-1.5, g=-1.5, E=0$ | 2D soliton res $5.58\times 10^{-16}$, PBC global gap $8.15\times 10^{-16}$ ($=0$); collar $C^{\mathrm{L}}=[-1,-1,-1,-1]$ ($\mu\ge 0.2150$ clean / $0.2100$ dis); core $C^{\mathrm{L}}=0$; disordered cylinder flux $\mathrm{SF}=+1$; back-action $\|\Delta H_{\mathrm{eff}}\|=0.0010 < 0.2150$ |
| **8** | Theorem 4B (Quantitative Kantorovich persistence ensemble) | 10 random linear+Kerr perturbations each | 10/10 persist on both Model I-sat (max res $1.47\times 10^{-14}$, linear scaling ratio $1.9998$) and Model I FP (max res $3.62\times 10^{-14}$, ratio $2.0028$) |

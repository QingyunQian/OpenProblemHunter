# One-Loop Amplitude Expansion of Self-Dual $\mathrm{AdS}_4$ Correlators (`PC-014493`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem ID:** `PC-014493` (short ID `PC-14493`)  
**Verdict:** **Negative result (complete structural resolution for all $n \ge 2$, both scalar SDYM and scalar SDG, under both Dirichlet and Neumann loop propagator boundary conditions).**

---

## Executive Summary of Main Results

We work on the Poincaré patch of Euclidean $\mathrm{AdS}_4$ ($R = 1$, $\Lambda = -3$),
$$ds^2 = \frac{dt^2 + dx^2 + dy^2 + dz^2}{z^2} = \frac{4(dw\,d\bar w - du\,dv)}{(u-v)^2}, \qquad z > 0,$$
using the light-cone scalar actions of self-dual Yang–Mills (SDYM) and self-dual gravity (SDG) of Chowdhury et al. (`arXiv:2411.04172`) and Gomez, Lipinski Jusinskas, Lipstein, and Lopez-Arcos (`arXiv:2610.32957`), regularized via **boundary-covariant dimensional regularization** $D = 4 - 2\varepsilon$ ($d = 3 - 2\varepsilon$ boundary dimensions plus $1$ bulk radial dimension $z > 0$, equivalently FDH / $(-2\varepsilon)$-dimensional $\vec\mu$-shift regularization) with **general homogeneous half-space loop propagator boundary conditions** $G_\eta(z_1, z_2; \vec\ell, \mu^2) = \frac{1}{2\omega}\big(e^{-\omega|z_1-z_2|} + \eta\, e^{-\omega(z_1+z_2)}\big)$ covering both **Dirichlet** ($\eta = -1$) and **Neumann** ($\eta = +1$).

We prove five exact theorems resolving every part of `PC-014493`:

1. **No tree-like rational amplitude expansion at one loop (Main Answer — NO for both SDYM and SDG):** Unlike the tree-level single-minus $(N+1)$-point correlators of `arXiv:2610.32957`, the one-loop all-plus $n$-point boundary correlators of scalar SDYM and scalar SDG in $\mathrm{AdS}_4$ do **not** admit an expansion into flat-space one-loop rational data on merged external data weighted by radial-energy poles (even modulo local boundary/curvature counterterms or the Doran–Monteiro–Wikeley Weyl-invariant non-local effective action `arXiv:2312.13267`).
2. **Exact preservation of the flat-space total-energy residue & exact evaluation of the Doran–Monteiro–Wikeley (DMW) conjecture (Theorem 2):** In the $2^m$-sector method-of-images expansion of any $m$-gon 1PI loop ($2 \le m \le n$), every sector with at least one reflected (image) edge pins the loop to $z = 0$ and carries no total-energy pole. **Only** the all-direct sector produces the leading total-energy singularity: a simple pole $E_{\mathrm{tot}}^{-1}$ in SDYM with residue $A_n^{(1),\,\mathrm{flat}}(1^+,\dots,n^+)$ (from the $\mu^4$ evanescent anomaly), and an $(n+1)$-th order pole $n!\,E_{\mathrm{tot}}^{-(n+1)}$ in SDG with residue $M_n^{(1),\,\mathrm{flat}}(1^+,\dots,n^+)$ (from the $\mu^8$ evanescent anomaly). The Weyl-invariant DMW non-local action (`arXiv:2312.13267`, eqs. (5.6)–(5.7)) reduces on $\mathrm{AdS}_4$ to a purely rational correlator that vanishes identically at $n = 2, 3$ and admits an exact merged-data radial-energy-pole expansion at $n \ge 4$ (with complete cancellation of all spurious poles), capturing the bulk UV-localized $\mu^2$-evanescent anomaly **only**; the ellipsis `$+\dots$` in DMW necessarily contains non-rational bulk-loop contributions.
3. **Why bulk loop integration in $\mathrm{AdS}_4$ breaks rationality (Theorem 3 — Witt-Index Obstruction & Non-Vanishing AdS Unitarity Cuts):** In flat $\mathbb{R}^4$, rationality and the vanishing of 2- and 3-point one-loop all-plus amplitudes rely on the total nullness (isotropy) of the light-cone plane $\operatorname{span}(\partial_u, \partial_w) \subset \mathbb{C}^4$, forcing $\langle q_u^2 \rangle = \frac{1}{4}\langle q_z^2 - q_t^2\rangle = 0$. On the 3D boundary $\mathbb{R}^3$ at $z = 0$, the nondegenerate metric $\eta_{\mu\nu}$ has **Witt index $\lfloor 3/2 \rfloor = 1 < 2$**: **no choice of light-cone coordinates** (including the alternative coordinates of Appendix B of `arXiv:2411.04172`) embeds a totally null 2-plane in the boundary. Breaking $z$-translation invariance at $z = 0$ therefore violates $\langle -\partial_z^2 \rangle = \langle q_t^2 \rangle$ in **every** image sector (and in the half-space truncation of the direct sector). Physically, by the AdS optical theorem / bulk cutting rules, 4D loop discontinuities factorize into tree-level single-minus $\mathrm{AdS}_4$ correlators, which—unlike flat-space single-minus tree amplitudes—are **strictly nonzero** for every $N \ge 2$, forcing genuine non-rational branch cuts.
4. **Complete exact closed-form proof for scalar SDYM at $n = 2, 3, 4$, and all $n \ge 2$ (Theorem 4):** We evaluate the exact off-shell and on-shell one-loop 2-point bubble $\mathcal{I}_2^{(\eta),\,\mathrm{SDYM}}(E_1, E_2, k; \varepsilon)$ in closed form for arbitrary $(E_1, E_2, k)$ and $\eta \in \{-1, +1\}$:
   - At $n = 2$ (on-shell $E_1 = E_2 = k$), where flat space and DMW give $0$, the $\mathrm{AdS}_4$ correlator is nonzero with a boundary-localized UV divergence $-\frac{k_w^2 k}{384\pi^2\,\varepsilon}$ (identical for Dirichlet and Neumann), a non-rational RG logarithm $+\frac{k_w^2 k}{192\pi^2}\log(2k)$, and exact finite rational constant $+\frac{1}{1152}$ (Dirichlet) or $-\frac{35}{1152}$ (Neumann) times $\frac{k_w^2 k}{\pi^2}$.
   - For all $n \ge 2$, heat-kernel power counting $T^{(m-5)/2+\varepsilon}$ plus Bose/color antisymmetry at $m = 3$ proves that **every** 1PI $m$-gon with $m \ge 3$ is UV finite, and the **unique** UV divergence at all multiplicities is absorbed by a single local boundary counterterm $\delta S_{\mathrm{ct}}^{(2),\,\mathrm{SDYM}} \propto \frac{C_A}{\varepsilon}\int_{z=0} d^3x\,\mathrm{Tr}(\Phi\,\partial_z\partial_w^2\Phi)$ via the exact perturbiner identity $\partial_z \Phi_{1\cdots(n-1)}(0) = \mathcal{C}_{\mathrm{tree}}(1^+,\dots,(n-1)^+, n^-)$.
   - At $n = 3$, bubble-with-tree diagrams already contain non-rational logarithms $\log(E_{1,2,3})$ and $\log(2k_a)$.
   - At $n = 4$ and all $n \ge 4$, UV-finite double-tree bubbles $B^{(\eta)}(P_1, P_2)$ ($|P_1|, |P_2| \ge 2$) cancel all spurious poles $S_{P_1}^{-1} S_{P_2}^{-1}$ identically and produce an **exact, irreducible transcendental weight-2 dilogarithmic function** $\Phi_2(E_{P_1}, E_{P_2}, k_{P_1})$ whose symbol has non-vanishing antisymmetric part $(E_{P_1} + E_{P_2}) \wedge (E_{P_1} - k_{P_1})(E_{P_2} - k_{P_1}) \neq 0$.
5. **Exact results for scalar SDG and failure of the integrated differential double copy (Theorem 5):** We compute the exact 2-point SDG bubble in $\mathrm{AdS}_4$, proving that its direct $(++)$ boundary term is $-\frac{59}{7680\pi^2} k_w^4 k$, its general-$(E_1, E_2)$ UV pole is $-\frac{13}{2560\pi^2\,\varepsilon} k_w^4 (E_1+E_2)$ (identical for Dirichlet and Neumann because $c_1^{\mathrm{mix,SDG}}(x) \equiv 0$), and its exact on-shell $(-,-)$ closed form is $\frac{k_w^4 k}{\pi^2}\big[-\frac{13}{1280}(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi) - 2\log(2k)) - \frac{853}{19200}\big]$. While an **integrand-level** loop-momentum-dependent deformed differential double copy holds at every cubic vertex ($\mathcal{V}_a^{\mathrm{SDG}} = \hat{X}(K_a, \ell_a)\hat{\mathcal{D}}_{K_a|\ell_a}$), the operator $\hat{\mathcal{D}}_{K_a|\ell_a}$ depends explicitly on the internal loop momentum $(\vec\ell_a, \partial_{z_a})$ and does not commute with loop integration. Consequently, the **integrated** one-loop SDG correlators do **not** follow from the SDYM ones by the differential double copy of `arXiv:2610.32957`—proved both by the $n \ge 4$ flat-space residue ($\frac{1}{3}$ vs $\frac{1}{120}$) and explicitly at $n = 2$ by the invariant ratio $\mathcal{I}_{2,(++)}/\operatorname{Res}_{\varepsilon=0}\mathcal{I}_2^{(\eta)}|_{E=k}$: **$1$** in SDYM versus **$\frac{59}{78}$** in SDG (versus $\frac{16}{25}$ predicted by $\mathcal{D}_{1|2}^2$).

---

## 1. Setup, Actions, and Perturbative One-Loop Exactness

### 1.1 Conventions and Light-Cone Scalar Actions on Euclidean $\mathrm{AdS}_4$

Following `arXiv:2411.04172` and `arXiv:2610.32957`, we work on the Poincaré patch of Euclidean $\mathrm{AdS}_4$ ($R = 1$, $\Lambda = -3$, $z > 0$) with boundary coordinates $\vec{x} = (t, x, y) \in \mathbb{R}^3$ and light-cone coordinates
$$u = it + z, \qquad v = it - z, \qquad w = x + iy, \qquad \bar w = x - iy, \qquad u - v = 2z.$$
The partial derivatives and 4D flat Laplacian are
$$\partial_u = \frac{1}{2}(-i\partial_t + \partial_z), \qquad \partial_v = \frac{1}{2}(-i\partial_t - \partial_z), \qquad \partial_w = \frac{1}{2}(\partial_x - i\partial_y), \qquad \partial_{\bar w} = \frac{1}{2}(\partial_x + i\partial_y),$$
$$\Box_{\mathbb{R}^4} = \partial_t^2 + \partial_x^2 + \partial_y^2 + \partial_z^2 = 4(\partial_w\partial_{\bar w} - \partial_u\partial_v).$$
A boundary Fourier mode with 3-momentum $\vec{k} = (k_t, k_x, k_y)$ and radial decay rate $E > 0$ has wavefunction $e^{i\vec{k}\cdot\vec{x} - Ez}$, corresponding to complex 4-momentum $K = (\vec{k}, iE)$ with light-cone components
$$K_u = \frac{i}{2}(E - k_t), \qquad K_v = -\frac{i}{2}(E + k_t), \qquad K_w = \frac{1}{2}(k_x - i k_y), \qquad K_{\bar w} = \frac{1}{2}(k_x + i k_y),$$
so that $\partial_u e^{i\vec{k}\cdot\vec{x} - Ez} = i K_u e^{i\vec{k}\cdot\vec{x} - Ez}$ and $\partial_w e^{i\vec{k}\cdot\vec{x} - Ez} = i K_w e^{i\vec{k}\cdot\vec{x} - Ez}$. External on-shell boundary-to-bulk modes have $E = k \equiv |\vec{k}| = \sqrt{k_t^2 + k_x^2 + k_y^2}$ (null 4-momentum $K^2 = \vec{k}^2 - E^2 = 0$); off-shell multi-particle sub-modes arising from tree attachments carry $E_{P_1,\dots,P_r} = k_{P_1} + \dots + k_{P_r} \ge k_{P_1\cdots P_r}$ with Mandelstam virtuality $S_{P_1,\dots,P_r} \equiv k_{P_1\cdots P_r}^2 - E_{P_1,\dots,P_r}^2 \le 0$. We denote the kinematic structure constants by
$$X(K_1, K_2) = K_{1u} K_{2w} - K_{1w} K_{2u}, \qquad X_{1|2} \equiv i(K_{1w} K_{2u} - K_{1u} K_{2w}) = -i X(K_1, K_2).$$

1. **Scalar SDYM** (`arXiv:2411.04172` eq. (3.15), `arXiv:2610.32957` eq. (2.10)): Because SDYM is classically Weyl invariant, Weyl rescaling maps the $\mathrm{AdS}_4$ bulk action directly to flat half-space $z > 0$:
   $$S_{\mathrm{SDYM}} = \int_{z>0} d^4x\,\mathrm{Tr}\!\left[\bar\Phi\big(\Box_{\mathbb{R}^4}\Phi + i[\partial_u\Phi, \partial_w\Phi]\big)\right] = \int_{z>0} d^4x\,\mathrm{Tr}\!\left[\bar\Phi\Box_{\mathbb{R}^4}\Phi + \frac{i}{2}\bar\Phi[\{\Phi,\Phi\}]\right],$$
   where $\{f, g\} = \partial_u f\,\partial_w g - \partial_w f\,\partial_u g$.
2. **Scalar SDG** (`arXiv:2411.04172` eq. (3.24), `arXiv:2610.32957` eqs. (2.14), (4.1)): Introducing the Weyl-rescaled fields $\tilde\varphi \equiv \frac{\varphi}{2(u-v)} = \frac{\varphi}{4z}$ and $\bar{\tilde\varphi} \equiv \frac{\bar\varphi}{u-v} = \frac{\bar\varphi}{2z}$ (matching $\phi$ of `arXiv:2610.32957` eq. (4.1) up to overall normalization), the conformally coupled kinetic term $\sqrt{g}\,\bar\phi(\Box_{\mathrm{AdS}} + 2)\phi$ becomes the flat half-space kinetic term $\bar{\tilde\varphi}\Box_{\mathbb{R}^4}\tilde\varphi$, and the bulk action on $z > 0$ reads (setting $\kappa = 1$):
   $$S_{\mathrm{SDG}} = \int_{z>0} d^4x\,\bar{\tilde\varphi}\Big\{\Box_{\mathbb{R}^4}\tilde\varphi - z\big(\partial_w^2\tilde\varphi\,\partial_u^2\tilde\varphi - (\partial_u\partial_w\tilde\varphi)^2\big) - \big(\partial_w\tilde\varphi\,\partial_u\partial_w\tilde\varphi - \partial_u\tilde\varphi\,\partial_w^2\tilde\varphi\big)\Big\}.$$
   Both theories thus share the **identical** free kinetic operator $\Box_{\mathbb{R}^4}$ on $z > 0$ and the identical bulk-to-boundary propagator $e^{-kz}$ in $(\Phi, \bar\Phi)$ and $(\tilde\varphi, \bar{\tilde\varphi})$.

### 1.2 Theorem 1 (Exact One-Loop Functional Determinant and Perturbiner Dressing)

**Theorem 1.** *Let $\Phi_{\mathrm{cl}}(x, z)$ (resp. $\tilde\varphi_{\mathrm{cl}}(x, z)$) denote the exact classical solution of the SDYM (resp. SDG) equation of motion with prescribed boundary data $\Phi_{\mathrm{bdry}}(\vec{x})$ at $z = 0$ and $\bar\Phi_{\mathrm{cl}} = 0$. Under homogeneous boundary conditions for the fluctuations $(\delta\Phi, \delta\bar\Phi)$ at $z = 0$ with Green's function $G_\eta$, both scalar SDYM and scalar SDG are perturbatively one-loop exact, and the exact generating functional of all connected all-plus boundary correlators is*
$$W_{\mathrm{1-loop}}^{(\eta)}[\Phi_{\mathrm{bdry}}] = -\mathrm{Tr}\log\!\left(1 + G_\eta \circ \mathcal{K}[\Phi_{\mathrm{cl}}]\right) = \sum_{m=2}^{\infty} \frac{(-1)^m}{m}\,\mathrm{Tr}\!\left[\big(G_\eta \circ \mathcal{K}[\Phi_{\mathrm{cl}}]\big)^m\right],$$
*where the linearized fluctuation operator $\mathcal{K}[\Phi_{\mathrm{cl}}]$ is linear in $\Phi_{\mathrm{cl}}$:*
- *SDYM:* $\mathcal{K}_{\mathrm{SDYM}}[\Phi_{\mathrm{cl}}]\,\delta\Phi = i\big[\{\Phi_{\mathrm{cl}}, \delta\Phi\}\big]$,
- *SDG:* $\mathcal{K}_{\mathrm{SDG}}[\tilde\varphi_{\mathrm{cl}}]\,\delta\tilde\varphi = -2z\big(\partial_w^2\tilde\varphi_{\mathrm{cl}}\,\partial_u^2\delta\tilde\varphi + \partial_u^2\tilde\varphi_{\mathrm{cl}}\,\partial_w^2\delta\tilde\varphi - 2\partial_u\partial_w\tilde\varphi_{\mathrm{cl}}\,\partial_u\partial_w\delta\tilde\varphi\big) - 2\big(\partial_w\tilde\varphi_{\mathrm{cl}}\,\partial_u\partial_w\delta\tilde\varphi + \partial_u\partial_w\tilde\varphi_{\mathrm{cl}}\,\partial_w\delta\tilde\varphi - \partial_u\tilde\varphi_{\mathrm{cl}}\,\partial_w^2\delta\tilde\varphi - \partial_w^2\tilde\varphi_{\mathrm{cl}}\,\partial_u\delta\tilde\varphi\big)$.

*Proof.* Expanding $\Phi = \Phi_{\mathrm{cl}} + \delta\Phi$, $\bar\Phi = \delta\bar\Phi$ around the classical background ($\bar\Phi_{\mathrm{cl}} = 0$) leaves the exact fluctuation action
$$S_{\mathrm{fluct}} = \int_{z>0} d^4x\,\delta\bar\Phi\big(\Box_{\mathbb{R}^4} + \mathcal{K}[\Phi_{\mathrm{cl}}]\big)\delta\Phi + S_{\mathrm{cubic}}(\delta\bar\Phi, \delta\Phi, \delta\Phi).$$
Because the propagator connects exclusively $\langle \delta\Phi\,\delta\bar\Phi \rangle = G_\eta$ (while $\langle \delta\Phi\,\delta\Phi\rangle = \langle\delta\bar\Phi\,\delta\bar\Phi\rangle = 0$) and every cubic interaction carries one $\delta\bar\Phi$ and two $\delta\Phi$ slots, any connected $L$-loop graph with $V$ vertices, $I$ internal edges, and $E_-$ external barred legs satisfies $V = I + E_-$, hence $E_- = 1 - L$. Thus $L = 0$ gives $E_- = 1$ (tree-level single-minus), $L = 1$ gives $E_- = 0$ (all-plus one-loop), and $L \ge 2$ is impossible ($E_- < 0$). The Gaussian functional integral over $(\delta\Phi, \delta\bar\Phi)$ is therefore exact and equals $\det(\Box_{\mathbb{R}^4} + \mathcal{K}[\Phi_{\mathrm{cl}}])^{-1}$ (normalized against the free determinant $\det(\Box_{\mathbb{R}^4})^{-1}$). The $m = 1$ tadpole vanishes identically because $\mathcal{K}[\Phi_{\mathrm{cl}}]$ is antisymmetric in the derivatives $(\partial_u, \partial_w)$ (and $\mathrm{Tr}_{\mathrm{ad}}(T^a) = 0$ in SDYM). $\square$

**Consequence for multi-particle dressing:** Substituting the exact classical perturbiner of `arXiv:2610.32957` eqs. (3.2)–(3.3),
$$\Phi_{\mathrm{cl}}(x, z) = \sum_{P} T^{a_P} e^{i\vec{k}_P\cdot\vec{x}} \sum_{r=1}^{|P|} \sum_{P = Q_1\cdots Q_r} \Phi^{(r)}(Q_1,\dots,Q_r)\, e^{-E_{Q_1,\dots,Q_r} z},$$
directly into Theorem 1 expresses every $n$-point one-loop all-plus correlator as a finite sum over 1PI $m$-gon loops ($2 \le m \le n$) evaluated on pure exponential modes $e^{i\vec{k}_{P_a}\cdot\vec{x} - E_a z}$ (times polynomials in $z$ for SDG) with both **on-shell merged** modes ($r = 1$, $E_a = k_{P_a}$, $S_a = 0$, weighted by merged polarizations $\Phi^{(1)}(P_a)$) and **off-shell tree** modes ($r \ge 2$, $E_a = E_{Q_1,\dots,Q_r} > k_{P_a}$, $S_a < 0$, weighted by Berends–Giele currents $\Phi^{(r)}$).

---

## 2. Regularization and Loop Propagator Boundary Conditions

### 2.1 Boundary-Covariant Dimensional Regularization ($D = 4 - 2\varepsilon$)

We regulate all bulk loop integrals via **boundary-covariant dimensional regularization** on the Weyl-rescaled half-space $\mathbb{R}_+^{D} = \mathbb{R}^{3-2\varepsilon} \times \mathbb{R}_+$ with $D = 4 - 2\varepsilon$:
- The physical 3D boundary $\mathbb{R}^3$ is embedded in $\mathbb{R}^{3-2\varepsilon} = \mathbb{R}^3 \times \mathbb{R}^{-2\varepsilon}$, while the bulk radial coordinate $z \in (0, \infty)$ remains strictly one-dimensional.
- External boundary momenta $\vec{k}_a \in \mathbb{R}^3$ have vanishing $(-2\varepsilon)$-dimensional components ($k_{a,\perp} = 0$), and the light-cone derivatives $(\partial_u, \partial_w)$ act solely within the physical 4D coordinates $(t, x, y, z)$.
- The boundary loop momentum splits orthogonally as $\vec\ell_{[3-2\varepsilon]} = (\vec\ell_{[3]}, \vec\mu_{[-2\varepsilon]})$, with $\mu^2 \equiv \vec\mu^2$ and measure
  $$\int \frac{d^{3-2\varepsilon}\ell}{(2\pi)^{3-2\varepsilon}} = \int \frac{d^3\vec\ell}{(2\pi)^3} \int \frac{d^{-2\varepsilon}\vec\mu}{(2\pi)^{-2\varepsilon}}.$$

This prescription simultaneously preserves 3D boundary Euclidean invariance, matches the exact FDH / $(-2\varepsilon)$-dimensional $\mu^2$-regularization standard in flat-space light-cone SDYM and SDG (`arXiv:2312.13267` and references therein), and admits an exact Schwinger/heat-kernel representation.

### 2.2 General Homogeneous Loop Propagator Boundary Conditions

On $\mathbb{R}_+^{4-2\varepsilon}$, the fluctuation propagator $G_\eta(z_1, z_2; \vec\ell, \mu^2)$ solves $(-\partial_{z_1}^2 + \omega^2) G_\eta = \delta(z_1 - z_2)$ with $\omega \equiv \sqrt{\vec\ell^2 + \mu^2}$ and homogeneous boundary condition at $z = 0$ parameterized by $\eta \in \{-1, +1\}$:
- **Dirichlet ($\eta = -1$):** $\delta\Phi|_{z=0} = \delta\bar\Phi|_{z=0} = 0$ (matching the tree-level boundary conditions of `arXiv:2411.04172` and `arXiv:2610.32957`).
- **Neumann ($\eta = +1$):** $\partial_z\delta\Phi|_{z=0} = \partial_z\delta\bar\Phi|_{z=0} = 0$.

By the method of images, $G_\eta$ admits three equivalent exact representations:
$$G_\eta(z_1, z_2; \vec\ell, \mu^2) = \frac{1}{2\omega}\Big(e^{-\omega|z_1-z_2|} + \eta\, e^{-\omega(z_1+z_2)}\Big) = \int_{-\infty}^\infty \frac{d\ell_z}{2\pi}\frac{e^{i\ell_z(z_2-z_1)} + \eta\, e^{i\ell_z(z_2+z_1)}}{\vec\ell^2 + \ell_z^2 + \mu^2} = \int_0^\infty dt\, e^{-t(\vec\ell^2 + \mu^2)} K_\eta(z_1, z_2; t),$$
where $K_\eta(z_1, z_2; t)$ is the half-line heat kernel:
$$K_\eta(z_1, z_2; t) = \frac{1}{\sqrt{4\pi t}}\left(e^{-\frac{(z_1-z_2)^2}{4t}} + \eta\, e^{-\frac{(z_1+z_2)^2}{4t}}\right) = \sum_{\sigma \in \{+1, -1\}} \eta^{\frac{1-\sigma}{2}} \frac{e^{-\frac{(z_1 - \sigma z_2)^2}{4t}}}{\sqrt{4\pi t}}.$$
(We also track the unphysical no-image truncation $\eta = 0$ solely to separate half-space boundary effects from image reflections.)

---

## 3. Exact Flat-Space Residue & Evaluation of the Doran–Monteiro–Wikeley Action

### 3.1 Theorem 2 (Exact Flat-Space Total-Energy Residue for All $n \ge 4$)

For any 1PI $m$-gon loop ($m \ge 2$) dressed with external plane waves $e^{i\vec{k}_a\cdot\vec{x} - E_a z_a}$ ($\sum_{a=1}^m \vec{k}_a = 0$, $E_{\mathrm{tot}} = \sum_{a=1}^m E_a$), expanding the product of $m$ propagators into $2^m$ image sectors $\sigma = (\sigma_1, \dots, \sigma_m) \in \{\pm 1\}^m$ yields:
$$\mathcal{I}_m^{(\eta)}(K_1, \dots, K_m) = \sum_{\sigma \in \{\pm 1\}^m} \eta^{\#(-)}\, \mathcal{I}_m^{(\sigma)}(K_1, \dots, K_m).$$

**Theorem 2.** *For every $n \ge 4$ and either Dirichlet ($\eta = -1$) or Neumann ($\eta = +1$) loop propagators:*
1. *Every image sector with $\#(-) \ge 1$ contains at least one factor $e^{-\omega_a(z_a + z_{a-1})}$, which damps the center-of-mass radial coordinate $Z = \min_a z_a$ by $e^{-2\omega_a Z}$ and eliminates any pole at $E_{\mathrm{tot}} = 0$ (the $\omega_a \to 0$ region is phase-space suppressed by $d^{3-2\varepsilon}\ell \sim \omega^{2-2\varepsilon} d\omega$).*
2. *In the unique all-direct sector $\sigma = (+,+,\dots,+)$, translating $z_a = Z + y_a$ with $Z = \min_a z_a \in (0, \infty)$ integrates out $Z$ to yield:*
   - ***Scalar SDYM ($V = n$ vertices, $z^0$ scaling):*** *a simple total-energy pole $\frac{1}{E_{1,\dots,n}}$ whose residue as $E_{1,\dots,n} \to 0$ is identically the flat-space one-loop all-plus rational amplitude $A_n^{(1),\,\mathrm{flat}}(1^+, \dots, n^+)$ (generated solely by the $\mu^4$-evanescent region in $D = 4 - 2\varepsilon$; e.g. at $n = 4$, two loop orientations times the Euclidean box integral $\lim_{\varepsilon\to 0}\frac{\Gamma(2-\varepsilon)\Gamma(\varepsilon)}{\Gamma(-\varepsilon)}\int_{\Delta_3} d^3\alpha = -\frac{1}{6}$ reproduce the exact coefficient $\frac{1}{3(4\pi)^2}$ of `arXiv:2312.13267` eq. (3.1)).*
   - ***Scalar SDG ($V = n$ vertices, $z^n$ scaling in the leading flat-space vertex $z_a X^2$):*** *an $(n+1)$-th order total-energy pole $\frac{n!}{E_{1,\dots,n}^{n+1}}$ whose residue as $E_{1,\dots,n} \to 0$ is identically the flat-space one-loop all-plus rational amplitude $M_n^{(1),\,\mathrm{flat}}(1^+, \dots, n^+)$ (generated by the $\mu^8$-evanescent anomaly; e.g. at $n = 4$, two loop orientations times $\lim_{\varepsilon\to 0}\frac{\Gamma(4-\varepsilon)\Gamma(-2+\varepsilon)}{\Gamma(-\varepsilon)} = -3$ and the three-channel simplex integral $\sum_{\mathrm{cyc}}\int_{\Delta_3}(s\alpha_1\alpha_3 + t\alpha_2\alpha_4)^2 = \frac{7(s^2+t^2+u^2)}{5040}$ reproduce $2 \cdot 3 \cdot \frac{7}{5040} = \frac{1}{120}$, matching `arXiv:2312.13267` eq. (3.2) identically).*

*Proof.* In the Fourier $\ell_{a,z}$ representation of Section 2.2, $\partial_{z_a} e^{i\ell_{a,z} z_a} = i\ell_{a,z} e^{i\ell_{a,z} z_a}$ gives the exact flat-space light-cone vertex $-X(K_a, \ell_a)$ (SDYM) or $z_a X(K_a, \ell_a)^2 + i X(K_a, \ell_a)(\ell_{a,w} - K_{a,w})$ (SDG). In the all-direct sector, the exponent depends only on differences $z_a - z_{a-1}$, so the $Z \in (0, \infty)$ integral factors out $\int_0^\infty dZ\, e^{-E_{\mathrm{tot}} Z} = \frac{1}{E_{\mathrm{tot}}}$ (SDYM) or $\int_0^\infty dZ\, Z^n e^{-E_{\mathrm{tot}} Z} = \frac{n!}{E_{\mathrm{tot}}^{n+1}}$ (SDG, from the leading $z_a \approx Z$ terms). As $E_{\mathrm{tot}} \to 0$, the remaining $(n-1)$ relative $z$-integrals extend over $(-\infty, \infty)^{n-1}$ at leading order in $E_{\mathrm{tot}}$, imposing 4D $z$-momentum conservation $\ell_{a,z} - \ell_{a+1,z} = -i E_a$ at every vertex with $\sum_{a=1}^n E_a = 0$, which reduces identically to the flat-space $D = 4 - 2\varepsilon$ one-loop amplitude. All numerical prefactors ($\frac{1}{3}$ and $\frac{1}{120}$) are verified symbolically in `verify_all.py` (`TEST 2`). $\square$

### 3.2 Exact Evaluation of the Doran–Monteiro–Wikeley Conjectured Action on $\mathrm{AdS}_4$

Doran, Monteiro, and Wikeley (`arXiv:2312.13267`, eqs. (5.6)–(5.7)) conjectured Weyl-invariant curved-space quantum-corrected actions using the fourth-order Fradkin–Tseytlin–Paneitz (FTP) operator $\Delta_4$:
$$S_{\mathrm{q.c.SDYM}}^{\mathrm{DMW}} = S_{\mathrm{SDYM}} - \frac{a_{\mathfrak{g}}^2}{8}\int d^4x\,\sqrt{g}\,\mathrm{Tr}(F_{\mu\nu}F^{\mu\nu})\frac{1}{\Delta_4}\mathrm{Tr}(F_{\mu\nu}F^{\mu\nu}) + \dots,$$
$$S_{\mathrm{q.c.SDG-}\Lambda}^{\mathrm{DMW}} = S_{\mathrm{SDG-}\Lambda} - \frac{a_{\mathrm{G}}^2}{8}\int d^4x\,\sqrt{g}\,C^2 \frac{1}{\Delta_4} C^2 + \dots, \qquad \Delta_4\big|_{\mathrm{AdS}_4} = \Box_{\mathrm{AdS}}(\Box_{\mathrm{AdS}} + 2).$$
Because Euclidean $\mathrm{AdS}_4$ is conformally flat ($g_{mn} = z^{-2}\delta_{mn}$) and $\sqrt{g}\,\Delta_4 = \Box_{\mathbb{R}^4}^2$, $\sqrt{g}\,F^2 = F_{\mathrm{flat}}^2$, and $\sqrt{g}\,C^2 = C_{\mathrm{flat}}^2$ are Weyl invariant, the explicit non-local term in $S_{\mathrm{q.c.SDYM}}^{\mathrm{DMW}}$ reduces on $\mathrm{AdS}_4$ literally to its flat light-cone form (`arXiv:2312.13267` eq. (3.18)) restricted to the half-space $z > 0$:
$$S_{\mathrm{non-local}}^{\mathrm{DMW,\,SDYM}}\Big|_{\mathrm{AdS}_4} = -\frac{a_{\mathfrak{g}}^2}{32}\int_{z>0} d^4x \left(\frac{1}{\Box_{\mathbb{R}^4}}\,\mathrm{Tr}\big(\Phi\,\overleftrightarrow{P}^2\,\Phi\big)\right)^2.$$
Evaluating this functional on the classical perturbiner $\Phi_{\mathrm{cl}}$ with Dirichlet Green's function $G_D(z, z'; P)$ for $\Box_{\mathbb{R}^4}^{-1}$ gives:
1. **At $n = 2$ and $n = 3$:** **Identically zero** (since the non-local vertex is quartic in $\Phi$).
2. **At $n = 4$ (single $s$-channel, $P \equiv k_{12} = |\vec{k}_1 + \vec{k}_2|$):** Since $\int_0^\infty dz'\, G_D(z, z'; P)\, e^{-E_{1,2} z'} = \frac{1}{S_{1,2}}(e^{-E_{1,2} z} - e^{-P z})$, the $z$-integral evaluates in closed form to:
   $$\mathcal{C}_{4,\,s\text{-ch}}^{\mathrm{DMW}}(1^+,2^+,3^+,4^+) \propto \frac{X_{1|2}^2 X_{3|4}^2}{S_{1,2} S_{3,4}}\left(\frac{1}{E_{1,2,3,4}} - \frac{1}{E_{12,3,4}} - \frac{1}{E_{1,2,34}} + \frac{1}{E_{12,34}}\right) = X_{1|2}^2 X_{3|4}^2\,\frac{E_{1,2,3,4} + 2k_{12}}{2k_{12}\,E_{1,2,3,4}\,E_{1,2,34}^2\,E_{12,3,4}^2},$$
   where $E_{12,34} = k_{12} + k_{34} = 2k_{12}$. Remarkably, **all spurious poles $(k_{12} - E_{1,2})$ and $(k_{12} - E_{3,4})$ cancel identically**, the result is a pure rational function admitting an exact merged-data radial-energy-pole amplitude expansion, and its $E_{1,2,3,4} \to 0$ residue equals $X_{1|2}^2 X_{3|4}^2 / S_{1,2}^2$ (reproducing $A_4^{(1),\,\mathrm{flat}}$). Similarly, at arbitrary $n \ge 4$ (and in DMW SDG-$\Lambda$, where $C_{\mathrm{AdS}} \sim z\partial^4\tilde\varphi + \dots$), the explicit DMW term yields a **purely rational** merged-data expansion.

As we prove in Sections 4–6, the **actual** one-loop bulk correlators of scalar SDYM and scalar SDG in $\mathrm{AdS}_4$ deviate radically from this DMW prediction already at $n = 2, 3, 4$: the omitted `$+\dots$` terms in `arXiv:2312.13267` eqs. (5.6)–(5.7) necessarily include **UV divergences, RG logarithms, and weight-2 dilogarithms** generated by bulk loop integration in the presence of the boundary at $z = 0$.

---

## 4. Mechanism Breaking Rationality and the Amplitude Expansion

### 4.1 Theorem 3 (Witt-Index Obstruction and Non-Vanishing AdS Unitarity Cuts)

**Theorem 3.** *In Euclidean $\mathrm{AdS}_4$ with boundary at $z = 0$, no choice of four-dimensional light-cone coordinates $(u, v, w, \bar w)$ can preserve the flat-space isotropic cancellation $\langle q_u^2 \rangle = \langle q_w^2 \rangle = \langle q_u q_w \rangle = 0$ inside bulk loop integrals.*

*Proof.* In flat $\mathbb{R}^4$, the cubic vertices of scalar SDYM and SDG depend solely on derivatives $(\partial_u, \partial_w)$ spanning a 2-dimensional **totally null (isotropic) subspace** $W = \operatorname{span}(\partial_u, \partial_w) \subset \mathbb{C}^4$ with respect to the complexified flat metric $\delta_{mn}$ ($g^{uu} = g^{ww} = g^{uw} = 0$). Under $SO(4)$-invariant loop integration, any symmetric 2-tensor average satisfies $\langle q_m q_n \rangle \propto \delta_{mn}$, so its restriction to $W$ vanishes identically: $\langle q_u^2 \rangle = \frac{1}{4}\langle q_z^2 - q_t^2 \rangle = 0$, $\langle q_w^2 \rangle = \langle q_u q_w \rangle = 0$. This kills all 2- and 3-point one-loop all-plus diagrams identically in $D = 4 - 2\varepsilon$ and eliminates all 4D ($\mu = 0$) cuts for $n \ge 4$.

In Poincaré $\mathrm{AdS}_4$, the boundary hyperplane $T(\partial\mathrm{AdS}_4) \cong \mathbb{C}^3$ carries the nondegenerate 3D metric $\eta_{\mu\nu}$. By elementary bilinear algebra, the **Witt index** (maximal dimension of a totally isotropic subspace) of $(\mathbb{C}^3, \eta)$ is $\lfloor 3/2 \rfloor = 1 < 2$. Hence **no** 2-dimensional totally isotropic subspace $W \subset \mathbb{C}^4$ can lie inside the 3D boundary hyperplane $z = 0$—a fact reflected directly in Appendix B of `arXiv:2411.04172`, where moving $(u, v)$ onto the boundary necessarily forces $w = x^1 + iz$ to depend on $z$. Consequently, at least one of $(\partial_u, \partial_w)$ must mix the radial derivative $\partial_z$ with a boundary derivative (here $\partial_u = \frac{1}{2}(-i\partial_t + \partial_z)$). Because the boundary at $z = 0$ breaks $z$-translation invariance, the radial propagator $G_\eta(z_1, z_2)$ breaks the $SO(4)$ symmetry down to $SO(3)_{\mathrm{bdry}}$, so $\langle -\partial_z^2 \rangle_{\mathrm{half\text{-}space}} \neq \langle q_t^2 \rangle_{\mathrm{bdry}}$ and therefore $\langle q_u^2 \rangle_{\mathrm{AdS}_4} \neq 0$. $\square$

**Physical interpretation (AdS Optical Theorem / Bulk Unitarity):** In flat space, generalized unitarity cuts of one-loop all-plus amplitudes glue on-shell tree-level single-minus amplitudes, which vanish identically for $N \ge 3$ by classical integrability; hence all 4D branch cuts vanish and flat-space one-loop all-plus amplitudes are purely rational. In $\mathrm{AdS}_4$, bulk cutting rules relate discontinuities of one-loop Witten diagrams to tree-level single-minus boundary correlators $\mathcal{C}_{\mathrm{tree}}(1^+, \dots, N^+, (N+1)^-)$ (`arXiv:2411.04172`, `arXiv:2610.32957`), which are **strictly nonzero** for every $N \ge 2$ because $z$-momentum is not conserved. Therefore, 4D bulk loop integration **must** produce non-rational branch cuts (logarithms and polylogarithms).

---

## 5. Exact All-Order Proof for Scalar SDYM ($n = 2, 3, 4$, and Arbitrary $n$)

### 5.1 Exact Closed-Form Solution of the 2-Point SDYM Bubble for Arbitrary $(E_1, E_2, k)$

Consider a single 1PI 2-gon loop in scalar SDYM with boundary 3-momentum $\vec{k}_1 = -\vec{k}_2 = \vec{k}$ ($k = |\vec{k}|$), arbitrary positive radial energies $E_1, E_2 > 0$, and loop propagator $G_\eta$ ($\eta \in \{-1, +1\}$). Introducing Schwinger parameters $t_1 = (1-x)T$, $t_2 = xT$ ($T > 0$, $x \in [0, 1]$), shifting $\vec\ell = \vec{q} - x\vec{k}$, and performing the exact $(3-2\varepsilon)$-dimensional Gaussian integral over $\vec{q}$ (using $\langle q_t^2 \rangle = \langle q_x^2 \rangle = \langle q_y^2 \rangle = \frac{1}{2T}$, $\langle q_w^2 \rangle = \langle q_t q_w \rangle = 0$), all dependence on $k_t$ cancels identically and we obtain:
$$\langle \mathcal{V}_1 \mathcal{V}_2 \rangle_{\vec{q}} = \frac{k_w^2}{4}\left[\frac{1}{2T} + (\partial_{z_1} - x E_1)(\partial_{z_2} - (1-x) E_2)\right],$$
where $\partial_{z_1}$ acts on $K_\eta(z_2, z_1; t_1)$ and $\partial_{z_2}$ acts on $K_\eta(z_1, z_2; t_2)$. Thus the complete 2-point bubble integral is
$$\mathcal{I}_2^{(\eta),\,\mathrm{SDYM}}(E_1, E_2, k; \varepsilon) = \frac{k_w^2}{4(4\pi)^{\frac{3}{2}-\varepsilon}} \int_0^1 dx \int_0^\infty dT\, T^{-\frac{1}{2}+\varepsilon} e^{-x(1-x)k^2 T} \int_0^\infty dz_1 \int_0^\infty dz_2\, e^{-E_1 z_1 - E_2 z_2} \left[\frac{1}{2T} + (\partial_{z_1} - x E_1)(\partial_{z_2} - (1-x)E_2)\right] K_\eta(z_2, z_1; t_1) K_\eta(z_1, z_2; t_2).$$
Decomposing into the four image sectors $\mathcal{I}_2^{(\eta)} = \mathcal{I}_{2,(++)} + \eta^2 \mathcal{I}_{2,(--)} + \eta\,\mathcal{I}_{2,\mathrm{mix}}$ (with $\eta^2 = 1$ for both Dirichlet and Neumann), we evaluate **every sector in exact closed form** (putting $\mathcal{I}_{2,\alpha} \equiv \frac{k_w^2}{32\pi^2} \widetilde{M}_\alpha$, since $\frac{1}{4(4\pi)^{3/2}\sqrt{\pi}} = \frac{1}{32\pi^2}$):

#### Theorem 4 (Exact Closed-Form 2-Point SDYM Bubble and All-$n$ Consequences)

**Theorem 4A (Exact 2-Point Bubble for Arbitrary $E_1, E_2, k$ and $\eta = \pm 1$).** *In $D = 4 - 2\varepsilon$ boundary-covariant dimensional regularization, the four sectors of the scalar SDYM 2-point bubble evaluate identically to:*

1. **Direct-Direct $(+,+)$ Sector (Exact Total Derivative $\implies$ Pure Boundary Term):**  
   Setting $Z = \frac{z_1+z_2}{2} \in (\frac{|y|}{2}, \infty)$ and $y = z_1 - z_2$, integrating out $Z$ gives $\frac{1}{E_1+E_2}$. With $A = x(1-x)T$, the $y$-integrand decomposes identically as
   $$B_{++}(y)\,e^{-\frac{y^2}{4A}-E_1 y} = \frac{d}{dy}\!\left[\left(\frac{y}{2T} - E_2 x(1-x)\right) e^{-\frac{y^2}{4A}-E_1 y}\right] \quad (y > 0),$$
   and symmetrically for $y < 0$ ($E_1 \leftrightarrow E_2$). The half-line integrals collapse purely to the $y = 0$ boundary values $+E_2 x(1-x)$ and $+E_1 x(1-x)$, whose sum cancels $(E_1 + E_2)$ identically! Integrating $T^{-\frac{3}{2}+\varepsilon} e^{-x(1-x)k^2 T}$ yields the **UV-finite, $E_1, E_2$-independent** boundary term:
   $$\widetilde{M}_{++}(E_1, E_2, k) = -\frac{k}{12} \qquad \Longleftrightarrow \qquad \mathcal{I}_{2,(++)}^{\mathrm{SDYM}}(E_1, E_2, k) = -\frac{k_w^2\, k}{384\pi^2}.$$
   *(In full flat space $y \in (-\infty, \infty)$ with $E_2 = -E_1$, the boundary terms at $y = \pm\infty$ vanish and the integral is identically $0$.)*

2. **Double-Image $(-,-)$ Sector (Exact $1/\varepsilon$ UV Divergence and $\log(E_a + k)$ Branch Cuts):**  
   Setting $u = z_1 + z_2 \in (0, \infty)$ and $v = z_1 - z_2 \in (-u, u)$, integrating over $v$ yields $\frac{e^{-E_2 u} - e^{-E_1 u}}{E_1 - E_2}$. Integrating by parts in $T$ eliminates the $T^{-7/2+\varepsilon}$ term, after which the $T$-integral yields modified Bessel functions $K_{3/2-\varepsilon}(ku)$ and $K_{1/2-\varepsilon}(ku)$ with the $x$-dependence factoring out completely as $B(2-\varepsilon, 2-\varepsilon)$. Evaluating the resulting hypergeometric $u$-integrals via Euler's transformation collapses all $\varepsilon \to 0$ terms to elementary functions (no dilogarithms in $(-,-)$):
   $$\widetilde{M}_{--}(E_1, E_2, k; \varepsilon) = -\frac{E_1 + E_2}{24}\left(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi)\right) - \frac{E_1 + E_2}{9} - \frac{k}{6} + \frac{(E_1^2 - k^2)\log(E_1 + k) - (E_2^2 - k^2)\log(E_2 + k)}{12(E_1 - E_2)} + O(\varepsilon).$$
   In the equal-energy limit $E_1 = E_2 = E$:
   $$\widetilde{M}_{--}(E, E, k; \varepsilon) = -\frac{E}{12}\left(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi) - 2\log(E + k)\right) - \frac{5E}{36} - \frac{k}{4} + O(\varepsilon).$$

3. **Single-Image Mixed $(+,-) + (-,+)$ Sector (UV-Finite, Irreducible Weight-2 Dilogarithms):**  
   In the $T \to 0$ expansion, the $O(\sqrt{T})$ coefficient vanishes identically ($c_1^{(+-)}(x) + c_1^{(-+)}(x) \equiv 0$), so the mixed sector is **100% UV-finite** ($\varepsilon \to 0$). Performing the exact momentum-space $(u = \omega_1 + \omega_2, v = \omega_1 - \omega_2)$ integration together with the exact $\mu^2$-regularization shift $-\frac{E_1+E_2+2k}{12}$ yields the closed form:
   $$\begin{aligned}
   \widetilde{M}_{\mathrm{mix}}(E_1, E_2, k) &= \frac{3 E_1^2 E_2^2 - E_1^2 E_2 k - E_1 E_2^2 k - 2 E_1^2 k^2 - 2 E_2^2 k^2 + E_1 E_2 k^2 - E_1 k^3 - E_2 k^3}{8 k^3} \\
   &\quad -\frac{(E_1^2 - k^2)(3 E_1 E_2^2 - 2 E_1 k^2 + E_2 k^2)}{8 k^4}\log\!\left(\frac{E_1 + k}{E_1 + E_2}\right) \\
   &\quad -\frac{(E_2^2 - k^2)(3 E_1^2 E_2 + E_1 k^2 - 2 E_2 k^2)}{8 k^4}\log\!\left(\frac{E_2 + k}{E_1 + E_2}\right) \\
   &\quad -\frac{S_1 S_2 (3 E_1 E_2 + k^2)}{16 k^5}\,\Phi_2(E_1, E_2, k),
   \end{aligned}$$
   where $S_a = k^2 - E_a^2$ and the transcendental weight-2 dilogarithm function is
   $$\begin{aligned}
   \Phi_2(E_1, E_2, k) &\equiv \mathrm{Li}_2\!\left(-\frac{E_2 - k}{E_1 + k}\right) - \mathrm{Li}_2\!\left(-\frac{E_2 + k}{E_1 + k}\right) + \mathrm{Li}_2\!\left(-\frac{E_1 - k}{E_2 + k}\right) - \mathrm{Li}_2\!\left(-\frac{E_1 + k}{E_2 + k}\right) \\
   &= \mathrm{Li}_2\!\left(-\frac{E_2 - k}{E_1 + k}\right) + \mathrm{Li}_2\!\left(-\frac{E_1 - k}{E_2 + k}\right) + \frac{\pi^2}{6} + \frac{1}{2}\log^2\!\left(\frac{E_2 + k}{E_1 + k}\right),
   \end{aligned}$$
   with the second equality following from Landen's inversion identity $\mathrm{Li}_2(z) + \mathrm{Li}_2(1/z) = -\frac{\pi^2}{6} - \frac{1}{2}\log^2(-z)$.

Every identity in Theorem 4A is verified symbolically and cross-checked to high precision against independent heat-kernel numerical quadrature in `verify_all.py` (`TEST 3`). Notable special limits:
- **Half-on-shell ($E_2 = k$, $S_2 = 0$):** Both the logarithms and $\Phi_2$ vanish identically, giving $\widetilde{M}_{\mathrm{mix}}(E_1, k, k) = -\frac{E_1 + 3k}{8}$.
- **On-shell 2-point correlator ($E_1 = E_2 = k$, $n = 2$):** Summing all four sectors (with $\widetilde{M}_{\mathrm{mix}}(k, k, k) = -\frac{k}{2}$) gives the **exact, complete one-loop 2-point all-plus correlator** of scalar SDYM in $\mathrm{AdS}_4$ (up to the overall color/symmetry factor $-\frac{1}{2} C_A \delta^{a_1 a_2}$ from $-\frac{1}{2}\mathrm{Tr}(G_\eta\mathcal{K})^2$):
  $$\mathcal{I}_2^{(\eta),\,\mathrm{SDYM}}(k, k; \varepsilon) = \frac{k_w^2\, k}{\pi^2}\left[-\frac{1}{384}\left(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi) - 2\log(2k)\right) - \frac{17}{1152} - \frac{\eta}{64}\right] + O(\varepsilon),$$
  whose finite rational constant is $+\frac{1}{1152}$ for **Dirichlet** ($\eta = -1$) and $-\frac{35}{1152}$ for **Neumann** ($\eta = +1$). Thus already at $n = 2$—where both flat-space SDYM and the DMW action give identically $0$—the $\mathrm{AdS}_4$ one-loop correlator is **non-vanishing**, **UV-divergent**, and **non-rational** (containing $+\frac{k_w^2 k}{192\pi^2}\log(2k)$).
- **Smoothness as $k \to 0$:** Despite the apparent $k^{-5}$ factor in $\widetilde{M}_{\mathrm{mix}}$, the rational, logarithmic, and dilogarithmic terms cancel all inverse powers of $k$, leaving a finite smooth limit as $k \to 0$ (verified numerically in `TEST 3`).

### 5.2 Theorem 4B (All-$n$ UV Structure, Universal Boundary Counterterm, and Weight-2 Dilogarithms at $n \ge 4$)

**Theorem 4B.** *For arbitrary multiplicity $n \ge 2$ in scalar SDYM on $\mathrm{AdS}_4$ ($\eta \in \{-1, +1\}$):*
1. *(All-$m$ UV power counting and triangle cancellation.)* In Schwinger parameters $t_a = x_a T$ ($\sum_{a=1}^m x_a = 1$), rescaling $z_a = \sqrt{T}\, a_a$ in any image sector ($\#(-) \ge 1$) gives total UV scaling
   $$T^{(m-1) - \frac{3}{2} + \varepsilon - \frac{m}{2} + \frac{m}{2} - \frac{m}{2}} = T^{\frac{m-5}{2} + \varepsilon}.$$
   Hence **every 1PI $m$-gon with $m \ge 4$ is UV finite in all image sectors** (while the all-direct $m = 4$ box $T^{-1+\varepsilon}$ produces only the finite $\varepsilon/\varepsilon$ flat-space rational anomaly). At $m = 3$ (the 1PI triangle), the unique candidate $T^{-1+\varepsilon}$ UV divergence has leading degree-3 numerator
   $$\langle \mathcal{V}_1 \mathcal{V}_2 \mathcal{V}_3 \rangle_{\vec{q}}^{\mathrm{lead}} = \frac{i}{8} k_{1w} k_{2w} k_{3w}\left(\partial_{z_1}\partial_{z_2}\partial_{z_3} + \frac{\partial_{z_1} + \partial_{z_2} + \partial_{z_3}}{2T}\right),$$
   which is totally symmetric in $(1, 2, 3)$ and therefore **cancels identically** between the two opposite loop orientations $(1 \to 2 \to 3)$ and $(1 \to 3 \to 2)$ once dressed with the totally antisymmetric adjoint color factor $f^{a_1 c d} f^{a_2 d e} f^{a_3 e c} = \frac{1}{2} C_A f^{a_1 a_2 a_3}$.
2. *(Universal single boundary counterterm for all $n \ge 2$.)* Consequently, at **every** multiplicity $n \ge 2$, the **only** $1/\varepsilon$ UV divergence in scalar SDYM on $\mathrm{AdS}_4$ arises from the 2-point bubble dressed on one leg by the tree-level perturbiner $\Phi_{1\cdots(n-1)}(z)$ (note that dressing *both* legs by trees with $|P_1|, |P_2| \ge 2$ is UV-finite because $\Phi_{P_a}(0) = 0$ cancels the $(E_1 + E_2)$-linear UV pole identically!). Using the exact perturbiner boundary identity
   $$\partial_z \Phi_{1\cdots N}(0) = \sum_{i=2}^{N}\sum_{1\cdots N = P_1\cdots P_i} \frac{S_{P_1,\dots,P_i}\,\Phi^{(i)}(P_1,\dots,P_i)}{E_{P_1,\dots,P_i, N+1}} = \mathcal{C}_{\mathrm{tree}}\big(1^+, \dots, N^+, (N+1)^-\big)$$
   (verified explicitly for $N = 2, 3$ in `TEST 1`), every $1/\varepsilon$ UV pole at every $n \ge 2$ is universally cancelled by the **single** local boundary counterterm at $z = 0$:
   $$\delta S_{\mathrm{ct}}^{(2),\,\mathrm{SDYM}} = -\frac{C_A}{1536\pi^2\,\varepsilon}\int_{z=0} d^3x\,\mathrm{Tr}\!\left(\Phi\,\partial_z\partial_w^2\Phi\right)$$
   (normalized to the $-\frac{1}{2}\mathrm{Tr}(G_\eta\mathcal{K})^2$ functional determinant). In particular, at $n = 3$, the sum of the three bubble-with-tree UV poles has the non-vanishing, Bose-symmetric residue
   $$\sum_{\mathrm{cyc}} B^{(\eta)}(ij, k)\Big|_{1/\varepsilon} \propto \frac{k_{3w}^2 X_{1|2} + k_{1w}^2 X_{2|3} + k_{2w}^2 X_{3|1}}{E_{1,2,3}\,\varepsilon} = \frac{1}{\varepsilon}\left[-\frac{1}{2}k_{1w}k_{2w}(k_{1w}-k_{2w}) + \frac{2(k_{1w}^2 + k_{1w}k_{2w} + k_{2w}^2) X_{1|2}}{E_{1,2,3}}\right],$$
   whose finite counterpart contains the non-rational logarithms $\log(E_{1,2,3})$ and $\log(2k_a)$.
3. *(Irreducible transcendental weight-2 dilogarithms at every $n \ge 4$.)* For every $n \ge 4$, any partition of external legs into two clusters $(P_1, P_2)$ with $|P_1|, |P_2| \ge 2$ generates a double-tree bubble diagram $B^{(\eta)}(P_1, P_2)$. At $n = 4$, plugging $\Phi_{12}(z) = \frac{X_{1|2}}{S_{1,2}}(e^{-E_{1,2}z} - e^{-k_{12}z})$ and $\Phi_{34}(z) = \frac{X_{3|4}}{S_{3,4}}(e^{-E_{3,4}z} - e^{-k_{12}z})$ into Theorem 4A gives:
   $$B^{(\eta)}(12, 34) = \frac{X_{1|2} X_{3|4}}{S_{1,2} S_{3,4}}\Big[\mathcal{I}_2^{(\eta)}(E_{1,2}, E_{3,4}, k_{12}) - \mathcal{I}_2^{(\eta)}(E_{1,2}, k_{12}, k_{12}) - \mathcal{I}_2^{(\eta)}(k_{12}, E_{3,4}, k_{12}) + \mathcal{I}_2^{(\eta)}(k_{12}, k_{12}, k_{12})\Big].$$
   Its $1/\varepsilon$ UV pole cancels identically ($(E_{1,2}+E_{3,4}) - (E_{1,2}+k_{12}) - (k_{12}+E_{3,4}) + 2k_{12} = 0$), so $B^{(\eta)}(12, 34)$ is **100% UV-finite and scheme-independent**. In the mixed sector $\eta\,\widetilde{M}_{\mathrm{mix}}$, the spurious poles $S_{1,2}^{-1} S_{3,4}^{-1}$ cancel identically against $S_{1,2} S_{3,4}$ in front of $\Phi_2$, yielding the exact, non-vanishing weight-2 dilogarithmic term
   $$\left.B^{(\eta)}(12, 34)\right|_{\mathrm{Li}_2} = -\eta\,\frac{k_{12,w}^2 X_{1|2} X_{3|4}}{512\pi^2 k_{12}^5}\big(3 E_{1,2} E_{3,4} + k_{12}^2\big)\,\Phi_2(E_{1,2}, E_{3,4}, k_{12}).$$
   Computing the symbol of $\Phi_2(E_1, E_2, k)$ using $\mathcal{S}[\mathrm{Li}_2(z)] = -(1 - z) \otimes z$ shows that its antisymmetric part contains the non-vanishing wedge product
   $$\mathcal{S}[\Phi_2]_{\mathrm{antisym}} \supset (E_1 + E_2) \wedge \big((E_1 - k)(E_2 - k)\big) \neq 0,$$
   proving algebraically that $\Phi_2$ is an **irreducible weight-2 transcendental function** that cannot reduce to logarithms or rational functions. (At generic on-shell 4-point kinematics in `TEST 4`, $\Phi_2 \approx 0.907975 \neq 0$.) This proves beyond doubt that bulk loop integration in $\mathrm{AdS}_4$ breaks the rational tree-level amplitude expansion at every $n \ge 2$ (weight-1 logarithms at $n \ge 2$, irreducible weight-2 dilogarithms at $n \ge 4$). $\square$

---

## 6. Exact Results for Scalar SDG and Status of the Differential Double Copy

### 6.1 Integrand-Level Deformed Differential Double Copy

At each bulk vertex $a$ of a one-loop $m$-gon in scalar SDG (in Weyl-rescaled variables $\tilde\varphi, \bar{\tilde\varphi}$), the linearized fluctuation vertex acting on external mode $e^{i\vec{k}_a\cdot\vec{x} - E_a z_a}$ and incoming loop mode $e^{i\vec\ell_a\cdot\vec{x}} K_\eta(z_{a-1}, z_a; t_a)$ factors identically (`verify_all.py`, `TEST 5`):
$$\mathcal{V}_a^{\mathrm{SDG}} = \hat{X}(K_a, \ell_a)\Big[z_a \hat{X}(K_a, \ell_a) + i(\ell_{a,w} - k_{a,w})\Big] = \hat{X}(K_a, \ell_a)\,\hat{\mathcal{D}}_{K_a|\ell_a},$$
where, using $z_a e^{-E_a z_a} = -\frac{\partial}{\partial E_a} e^{-E_a z_a}$,
$$\hat{\mathcal{D}}_{K_a|\ell_a} = i(\ell_{a,w} - k_{a,w}) - \hat{X}(K_a, \ell_a)\frac{\partial}{\partial E_a}.$$
Thus **at the loop-integrand level** (prior to integrating over $(\vec\ell, \vec\mu)$ and $(z_1, \dots, z_m)$), every one-loop $m$-gon diagram in scalar SDG obeys the loop-momentum-dependent deformed differential double copy extending `arXiv:2411.04172` eq. (3.30) and `arXiv:2610.32957` eq. (4.13).

### 6.2 Theorem 5 (Exact 2-Point SDG Bubble and Failure of the Integrated Differential Double Copy)

Performing the exact $(3-2\varepsilon)$-dimensional Gaussian average $\langle \mathcal{V}_1^{\mathrm{SDG}} \mathcal{V}_2^{\mathrm{SDG}} \rangle_{\vec{q}}$ in Schwinger parameters $t_1 = (1-x)T$, $t_2 = xT$ again eliminates all $k_t$-dependence identically and yields a degree-4 polynomial in $(\partial_{z_1}, \partial_{z_2})$ times $k_w^4$ (verified to vanish identically in flat space $z_1, z_2 \in (-\infty, \infty)$, $E_2 = -E_1$ in `TEST 5`). Evaluating the half-space $z_1, z_2 > 0$ integrals yields:

**Theorem 5.** *For the 2-point one-loop all-plus bubble $\mathcal{I}_2^{(\eta),\,\mathrm{SDG}}(E_1, E_2, k; \varepsilon)$ of scalar SDG in $\mathrm{AdS}_4$ under $D = 4 - 2\varepsilon$ boundary-covariant dimensional regularization and homogeneous boundary conditions $\eta \in \{-1, +1\}$:*

1. **Direct-Direct $(+,+)$ Sector:** After integrating out $Z = \frac{z_1+z_2}{2} \in (\frac{|y|}{2}, \infty)$, all $\mathrm{erfc}$ integrals vanish identically and all three powers of $(E_1 + E_2)^{-3}$ cancel completely between $y > 0$ and $y < 0$, leaving the exact $E_1, E_2$-independent boundary term:
   $$\mathcal{I}_{2,(++)}^{\mathrm{SDG}}(E_1, E_2, k) = -\frac{k_w^4\, k}{\pi^2}\int_0^1 dx\,\frac{x(x-1)(3x-5)(3x+2)}{256} = -\frac{59}{7680\pi^2}\, k_w^4\, k.$$
2. **Double-Image $(-,-)$ Sector and Exact UV Pole:** Because the radial factors $z_1 z_2 \sim T$ compensate the two extra derivatives $\partial_{z_1}\partial_{z_2} \sim T^{-1}$, the UV scaling is $T^{-3/2+\varepsilon}$ (identical to SDYM, with zero $T^{-2+\varepsilon}$ pole!). For arbitrary $E_1, E_2 > 0$, the exact $1/\varepsilon$ UV pole is
   $$\left.\mathcal{I}_{2,(--)}^{\mathrm{SDG}}(E_1, E_2, k; \varepsilon)\right|_{1/\varepsilon} = -\frac{13}{2560\pi^2\,\varepsilon}\, k_w^4 (E_1 + E_2),$$
   and at on-shell kinematics $E_1 = E_2 = k$, the exact closed-form evaluation in $D = 4 - 2\varepsilon$ gives:
   $$\mathcal{I}_{2,(--)}^{\mathrm{SDG}}(k, k; \varepsilon) = \frac{k_w^4\, k}{\pi^2}\left[-\frac{13}{1280}\left(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi) - 2\log(2k)\right) - \frac{853}{19200}\right] + O(\varepsilon).$$
3. **Mixed Single-Image $(+,-)+(-,+)$ Sector:** Exact polar $R$-integration proves $c_1^{\mathrm{mix,SDG}}(x) \equiv 0$ (verified to $< 10^{-17}$ in `TEST 5`). Thus the $1/\varepsilon$ UV pole and the accompanying non-rational RG logarithm $+\frac{13}{640\pi^2} k_w^4 k \log(2k)$ are **identical** for both Dirichlet ($\eta = -1$) and Neumann ($\eta = +1$) loop propagators, corresponding to the local boundary counterterm $\delta S_{\mathrm{ct}}^{(2),\,\mathrm{SDG}} \propto \frac{1}{\varepsilon}\int_{z=0} d^3x\,\tilde\varphi\,\partial_z\partial_w^4\tilde\varphi$.
4. **Failure of the Integrated Differential Double Copy:** Because $\hat{\mathcal{D}}_{K_a|\ell_a}$ depends explicitly on the internal loop momentum $(\vec\ell_a, \partial_{z_a})$, it does not commute out of the bulk loop integral. Hence the **integrated** one-loop SDG boundary correlators do **not** follow from the integrated one-loop SDYM correlators by the differential double copy of `arXiv:2610.32957`. We exhibit **two** independent quantitative obstructions:
   - *(Flat-space residue obstruction, $n \ge 4$):* Already on the leading total-energy pole ($E_{\mathrm{tot}} \to 0$), the flat-space one-loop amplitudes $A_4^{(1)} \sim -\frac{i}{(4\pi)^2\cdot 3}\cdots$ ($\int \mu^4$) and $M_4^{(1)} \sim -\frac{i}{(4\pi)^2\cdot 120}(s^2+t^2+u^2)\cdots$ ($\int \mu^8$) are related only at loop-integrand level, not by an external differential operator.
   - *(Exact $\mathrm{AdS}_4$ bulk-loop obstruction at $n = 2$):* Compare the dimensionless ratio of the UV-finite direct $(++)$ half-space piece to the on-shell $1/\varepsilon$ UV residue (and RG logarithm):
     $$\left.\frac{\mathcal{I}_{2,(++)}}{\operatorname{Res}_{\varepsilon=0}\mathcal{I}_2^{(\eta)}}\right|_{E_1=E_2=k}^{\mathrm{SDYM}} = \frac{-1/384}{-1/384} = \mathbf{1}, \qquad \left.\frac{\mathcal{I}_{2,(++)}}{\operatorname{Res}_{\varepsilon=0}\mathcal{I}_2^{(\eta)}}\right|_{E_1=E_2=k}^{\mathrm{SDG}} = \frac{-59/7680}{-13/1280} = \mathbf{\frac{59}{78}} \neq 1.$$
     For 2-point external kinematics $\vec{k}_2 = -\vec{k}_1$, the tree-level differential double copy operator of `arXiv:2610.32957` is $\mathcal{D}_{1|2} = k_{2w} - k_{1w} - X_{1|2}\partial_{E_{1,2}} = -k_w\big(2 + \frac{1}{2}E_{1,2}\partial_{E_{1,2}}\big)$. Acting twice on the SDYM $E_{1,2}^0$ direct term gives $\mathcal{D}_{1|2}^2(1) = 4 k_w^2$, whereas acting twice on the SDYM $E_{1,2}^1$ UV pole gives $\mathcal{D}_{1|2}^2(E_{1,2}) = \frac{25}{4} k_w^2 E_{1,2}$, predicting the ratio $\mathbf{\frac{16}{25}} \neq \mathbf{\frac{59}{78}}$. $\square$

*(Remark on $m = 3$ in SDG: Unlike SDYM, where the antisymmetric color factor $f^{a_1 a_2 a_3}$ cancels the leading $T^{-1+\varepsilon}$ boundary UV divergence of the 1PI triangle between opposite loop orientations, scalar SDG has no color factor and its two loop orientations add symmetrically, permitting an additional cubic boundary counterterm $\propto \frac{1}{\varepsilon}\int_{z=0} d^3x\,(\partial_w^2\tilde\varphi)^3$ alongside the universal 2-point boundary counterterm.)*

---

## 7. Structural Summary Table

| Property | Flat-space 1-loop (SDYM / SDG) | DMW Weyl-invariant action on $\mathrm{AdS}_4$ (`2312.13267`) | Exact 1-loop scalar SDYM in $\mathrm{AdS}_4$ ($\eta = \pm 1$) | Exact 1-loop scalar SDG in $\mathrm{AdS}_4$ ($\eta = \pm 1$) |
| :--- | :--- | :--- | :--- | :--- |
| $n = 2$ all-plus | $0$ | $0$ | Nonzero: $-\frac{k_w^2 k}{384\pi^2\varepsilon} + \frac{k_w^2 k}{192\pi^2}\log(2k) + \text{const}(\eta)$ | Nonzero: $-\frac{13 k_w^4 k}{1280\pi^2\varepsilon} + \frac{13 k_w^4 k}{640\pi^2}\log(2k) + \text{const}(\eta)$ |
| $n = 3$ all-plus | $0$ | $0$ | Nonzero: 2-pt boundary UV pole + $\log(E_{1,2,3}), \log(2k_a)$ | Nonzero: boundary UV poles + non-rational $\log$s |
| $n \ge 4$ leading $E_{\mathrm{tot}} \to 0$ pole | $A_n^{(1),\,\mathrm{flat}}$ / $M_n^{(1),\,\mathrm{flat}}$ | Exact match ($E_{\mathrm{tot}}^{-1}$ / $E_{\mathrm{tot}}^{-(n+1)}$) | Exact match ($E_{\mathrm{tot}}^{-1}$, residue $A_n^{(1),\,\mathrm{flat}}$) | Exact match ($n!\,E_{\mathrm{tot}}^{-(n+1)}$, residue $M_n^{(1),\,\mathrm{flat}}$) |
| Analytic structure ($n \ge 4$) | Purely rational | Purely rational merged-data expansion | **Non-rational:** $\log$ + irreducible weight-2 $\mathrm{Li}_2$ ($\Phi_2$) | **Non-rational:** $\log$ + higher-weight polylogs |
| Tree-like rational amplitude expansion? | N/A | **Yes** (spurious poles cancel) | **NO** (broken by bulk loop integration & boundary $z=0$) | **NO** (broken by bulk loop integration & boundary $z=0$) |
| Differential double copy (`2610.32957`) | Integrand level only | Separate $F^2\Delta_4^{-1}F^2$ & $C^2\Delta_4^{-1}C^2$ | Integrand level: **Yes** (deformed, $\ell$-dependent) | Integrated level: **NO** (ratio $1$ vs $\frac{59}{78}$ vs $\frac{16}{25}$; $\frac{1}{3}$ vs $\frac{1}{120}$) |

---

## References

1. C. Chowdhury, A. Lipstein, J. Mei, I. Sachs, and P. Vanhove, *Light-cone actions and correlators of self-dual theories in $\mathrm{AdS}_4$*, JHEP 01 (2025) 172, `https://arxiv.org/abs/2411.04172`.
2. H. Gomez, R. Lipinski Jusinskas, A. Lipstein, and C. Lopez-Arcos, *All-multiplicity $\mathrm{AdS}_4$ correlators in the self-dual sector*, `https://arxiv.org/abs/2610.32957`.
3. G. Doran, R. Monteiro, and S. Wikeley, *On the anomaly interpretation of amplitudes in self-dual Yang-Mills and gravity*, JHEP 07 (2024) 139, `https://arxiv.org/abs/2312.13267`.

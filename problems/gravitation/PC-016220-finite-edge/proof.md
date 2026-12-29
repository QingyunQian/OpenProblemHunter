# Direct Full-Connection Finite-Edge Holonomy Insertion in Lorentzian Effective LQC Perturbations (PC-16220)

## Executive Summary

We implement finite-edge $\mathrm{SU}(2)$ holonomy corrections built directly from the **full connection** (homogeneous background plus linear and quadratic perturbations) inside the Lorentzian gravitational Hamiltonian constraint's own dependence on the connection, rather than adding an auxiliary term with free coefficients to an unchanged background-only seed. Expanding consistently to second order in cosmological perturbations—retaining all first-order terms, all second-order holonomy contributions multiplying background factors ($-4\sqrt{p}\,g\,\operatorname{Tr}\widetilde{K}^{(2)}$), and all spatial-derivative terms produced by finite edge length $2\mu$—we derive the exact anomaly conditions across all four perturbation sectors (scalar, vector, tensor, and Gauss) and solve them completely at linear perturbation order.

Our main results resolve both parts of **PC-16220**:

1. **Exact fixed-coefficient expansion (Models I–III and full-triad $\bar\mu(E)$):**
   - For the rotationally covariant ($S^2$-averaged) finite-edge holonomy of the full extrinsic curvature $K^i_a = c\delta^i_a + \delta K^i_a$ (Model I) and of the full Ashtekar–Barbero connection $A^i_a = \Gamma^i_a(E) + \gamma K^i_a$ (Model II), every coefficient in $\mathcal{H}_{\mathfrak{g}}^{(0)}, \mathcal{H}_{\mathfrak{g}}^{(1)}, \mathcal{H}_{\mathfrak{g}}^{(2)}$ is strictly fixed by the holonomy insertion.
   - At $O(k^0)$ (the local zero-derivative limit of the full-connection holonomy), the linear trace coefficient automatically gives $a_t(0) = a_l(0) = g\partial_c g = \mathcal{H}$ ($\alpha_1 = 0$ without counterterms), and if the $\bar\mu$-scheme length $\bar\mu(E) = \lambda(\det E)^{-1/6}$ is also perturbed, $\alpha_2 = 0$ automatically as well. Moreover, combining $\widetilde{K}^{(1)}\widetilde{K}^{(1)}$ with the second-order background-multiplied holonomy term $-4\sqrt{p}\,g\,\operatorname{Tr}\widetilde{K}^{(2)}$ satisfies the two scalar anomaly relations $c_{tl}^{\mathrm{hol}}(0) + 2c_{ll}^{\mathrm{hol}}(0) = -4\Omega_0$ and $c_{tt}^{\mathrm{hol}}(0) - c_{ll}^{\mathrm{hol}}(0) = -2\Omega_0$ identically to all orders in $\bar\mu\gamma c$ with **zero** $(\delta K)^2$ counterterm, leaving a **nonzero** fixed coefficient $c_{ll}^{\mathrm{hol}}(0) = \frac{26}{15}\bar\mu^2\gamma^2 c^2 + O(\bar\mu^4)$.
   - By contrast, an axis-aligned cubic-lattice edge holonomy (Model III) generates an $\mathrm{SO}(3)$-breaking $\sum_a (\delta K^a_a)^2$ term with fixed coefficient $c_{\mathrm{diag}} = \frac{2}{3}\bar\mu^2\gamma^2 c^2 + O(\bar\mu^4)$ already at $k=0$, violating spatial diffeomorphism covariance unless anisotropic counterterms are introduced.
2. **Complete solution of the anomaly-freedom conditions (Part (i)):**
   - **Tensor sector ($m=\pm 2$):** Decouples identically from $\mathbb{G}, \mathbb{D}, \mathcal{H}^{(1)}$; all fixed full-connection holonomy terms (including Model II's $\delta\Gamma_T, \Gamma^{(2)}_T$ spin-connection contributions, $O(k^0)$ kinetic shift $c_{\mathrm{sq}}^{\mathrm{hol}}(0) = 1 + \frac{3}{5}\bar\mu^2\gamma^2 c^2 + O(\bar\mu^4) \ne \Omega_0$, $O(k^1)$ chiral birefringence, and $O(k^2)$ dispersion) close the algebra with **zero** tensor counterterms.
   - **Vector ($m=\pm 1$) and Gauss sectors:** Close identically for arbitrary fixed $k$-dependent holonomy coefficients $(vK_{12}, vK_{11}, vK_{22}, c_A)$ via unique purely gravitational counterterms (with the $\delta K$ Gauss anomaly vanishing identically before adding counterterms).
   - **Scalar sector ($m=0$):** Solving the complete 15-equation $k$-dependent anomaly system proves:
     - Without counterterms, the raw full-connection holonomy insertion is anomalous in $\{\mathbb{H},\mathbb{G}\}$, $\{\mathbb{H},\mathbb{D}\}$, and $\{\mathbb{H},\mathbb{H}\}$.
     - With standard local 2-derivative background-only counterterms $\alpha_i(c,p), \beta_j(c,p)$ (`1111.3535`, `2409.06441`), anomaly freedom forces $c_{ll} = 0$ at $k=0$ (erasing the $k=0$ full-connection $(\delta K)^2$ shift back into the seed) and fails outright to absorb the nonpolynomial $k\mu$-dependence at finite edge length.
     - Even with arbitrary regular matter-gravity counterterms in $\mathcal{H}^{(2)}$, regularity at scalar turnarounds ($\bar\pi = 0$) and $V(\bar\phi)$-independence strictly force the trace condition $2a_t + a_l = 3\mathcal{H}$ and the two $(\delta K)^2$ relations $c_{tl} + 2c_{ll} = -4\partial_c a_l$, $c_{tt} - c_{ll} = 2\partial_c a_l - 4\partial_c a_t$.
     - Once those conditions and the $\bar\mu$-scheme relation $g - 2p\partial_p g - c\partial_c g = 0$ hold, **all** scalar brackets close identically off-shell using **purely gravitational** higher-derivative / finite-range counterterms (zero matter counterterms except the required $\Omega_s(c,p;k)$ multiplying $(\nabla\delta\phi)^2$) for arbitrary fixed $(c_{ll}(c,p;k), \delta a(c,p;k), B_3(c,p;k))$:
       * **Branch 1 ($\delta a = 0$, $B_3 = 1$, fixed $c_{ll} = c_{ll}^{\mathrm{hol}}(c,p;k)$):** Preserves the seed deformation $\Omega_s = \Omega_0 = \cos(2\bar\mu\gamma c)$ and uniquely completes the fixed $c_{ll}^{\mathrm{hol}}(c,p;k)$ into $\frac{c_{ll}^{\mathrm{hol}}(c,p;k)}{p^{3/2}}|\mathcal{Q}_s|^2$, where $\mathcal{Q}_s = p(\delta K_L - \delta K_\perp) - c\,\delta E_\perp + (c + \frac{k^2}{2\mathcal{H}})\delta E_L$ is a purely gravitational Dirac observable equal on-shell to $-\frac{\kappa}{2}\Pi_{\mathcal{R}}$.
       * **Branch 2 (fixed $c_{ll} = c_{ll}^{\mathrm{hol}}(c,p;k)$ and fixed finite-edge anisotropy $\delta a = \delta a^{\mathrm{hol}}(c,p;k) = -\frac{2}{45}k^2\bar\mu^2\mathcal{H} + O(k^4\bar\mu^4)$, $B_3 = 1$):** Deforms the hypersurface-deformation algebra to a **genuinely wavenumber-dependent** structure function $\Omega_s(c,p;k)$ whose $k\to 0$ limit already shifts from $\cos(2\bar\mu\gamma c)$ to $1 - \frac{32}{15}\sin^2(\bar\mu\gamma c) + \frac{2}{15}\sin^4(\bar\mu\gamma c)$ plus $O(k^2\bar\mu^2)$ dispersion.
3. **Physical scalar and tensor equations and unabsorbability (Part (ii)):**
   - In Branch 1, the exact reduced scalar equation is $(Z_s^2\mathcal{R}_k')' + z_s^2\Omega_0 k^2\mathcal{R}_k = 0$ with $Z_s^{-2}(c,p;k) = z_s^{-2} + \frac{\kappa}{4p} c_{ll}^{\mathrm{hol}}(c,p;k)$, modifying the scalar effective sound speed and pump field with **zero free parameters**; in Branch 2, the exact canonical system $(\mathcal{R}_{\delta a}', \Pi_{\delta a}')$ further acquires the $k$-dependent $\Omega_s(c,p;k)$ and mixing coefficient $B_{\delta a}$. Together with the fixed tensor Hamiltonian modifications (Models I & II), **both** scalar and tensor transfer matrices and primordial power spectra acquire fixed holonomy corrections that cannot be absorbed into the local 2-derivative background counterterms of `1111.3535`/`2409.06441`.
   - **Honest counterterm-freedom qualification:** Because $\frac{f(c,p;k)}{p^{3/2}}|\mathcal{Q}_s|^2$ and any $m=\pm 2$ tensor quadratic functional are homogeneous solutions of the linear anomaly equations, allowing unconstrained higher-derivative / finite-range counterterms can still shift or remove these terms while keeping closure. Thus anomaly freedom alone does not force a unique primordial power spectrum without specifying both the full-connection holonomy prescription and the admissible counterterm class.

All algebraic expansions, 20-field classical GR brackets, off-shell anomaly solutions, and reduced Hamilton equations are verified symbolically to zero in `verify.py` (output recorded in `check.txt`).

---

## 1. Classical Lorentzian Constraints and Exact 20-Field Fourier Framework

We work in real Ashtekar–Barbero variables $(E^a_i, A^i_a)$ with $A^i_a = \Gamma^i_a(E) + \gamma K^i_a$, $\kappa = 8\pi G$, $\gamma \ne 0$, and canonical Poisson bracket $\{K^i_a(\mathbf{x}), E^b_j(\mathbf{y})\} = \kappa\,\delta^i_j\delta^b_a\,\delta^{(3)}(\mathbf{x}-\mathbf{y})$, coupled to a minimally coupled scalar field $(\phi, \pi_\phi)$ with potential $V(\phi)$ and $\{\phi(\mathbf{x}), \pi_\phi(\mathbf{y})\} = \delta^{(3)}(\mathbf{x}-\mathbf{y})$. Perturbing around a spatially flat FLRW background (removing the zero mode of perturbations on a fiducial cell of unit coordinate volume),
$$
E^a_i = p\,\delta^a_i + \delta E^a_i, \qquad K^i_a = c\,\delta^i_a + \delta K^i_a, \qquad \phi = \bar\phi + \delta\phi, \qquad \pi_\phi = \bar\pi + \delta\pi,
$$
with $p = a^2 > 0$, $v \equiv \bar\pi/p$, $\{c, p\} = \kappa/3$, $\{\bar\phi, \bar\pi\} = 1$, and lapse/shift/Gauss multipliers $N = \bar N + \delta N$, $N^a = \delta N^a$, $\Lambda^i = \delta\Lambda^i$.

In classical Lorentzian GR, the gravitational Hamiltonian constraint is
$$
\mathbb{H}_{\mathfrak{g}}[N] = \frac{1}{2\kappa}\int d^3x\,N\,\frac{E^c_j E^d_k}{\sqrt{|\det E|}}\Bigl[\epsilon_i{}^{jk} F^i_{cd}(A) - 2(1+\gamma^2) K^j_{[c} K^k_{d]}\Bigr].
\tag{1}
$$
Using $A^i_a = \Gamma^i_a(E) + \gamma K^i_a$, the term linear in $D^{(\Gamma)}_{[c} K^i_{d]}$ cancels modulo the Gauss constraint and boundary terms, leaving the exact classical decomposition
$$
\mathcal{H}_{\mathfrak{g}}^{\mathrm{GR}} = \underbrace{-2\,\frac{E^c_j E^d_k}{\sqrt{|\det E|}}\,K^j_{[c} K^k_{d]}}_{\mathcal{H}_K} \;-\; \underbrace{\sqrt{|\det E|}\,{}^{(3)}\!R(E)}_{\mathcal{H}_R}.
\tag{2}
$$
As standard in effective LQC (`1111.3535`, `1206.6736`, `2409.06441`, `2506.14308`), the Gauss and diffeomorphism constraints are kept unmodified at second perturbative order:
$$
\mathbb{G}[\delta\Lambda^i] = \frac{1}{\kappa}\int d^3x\,\delta\Lambda^i\bigl(p\,\epsilon_{ij}{}^a\delta K^j_a + c\,\epsilon_{ia}{}^j\delta E^a_j\bigr),
\qquad
\mathbb{D}[\delta N^a] = \int d^3x\,\delta N^a\!\left[\frac{1}{\kappa}\bigl(p(\partial_a\delta K^b_b - \partial_i\delta K^i_a) - c\,\delta^j_a\partial_b\delta E^b_j\bigr) + \bar\pi\,\partial_a\delta\phi\right].
\tag{3}
$$

Because both the FLRW background and our isotropic finite-edge holonomy insertions are $\mathrm{SO}(3)$ rotationally covariant, we work in Fourier space and without loss of generality align a single wavevector pair $\pm\mathbf{k}$ along $\mathbf{k} = (0,0,k)$ ($k > 0$), with $\partial_a \to \pm i k \delta_{a3}$ and canonical brackets $\{\delta K^i_a(\mathbf{k}), \delta E^b_j(-\mathbf{k})\} = \kappa\,\delta^i_j\delta^b_a$, $\{\delta\phi(\mathbf{k}), \delta\pi(-\mathbf{k})\} = 1$. Expanding $-\sqrt{|\det E|}\,{}^{(3)}\!R(E)$ directly from the perturbed 3-metric $q_{ab} = \det(E)\,(E E^T)^{-1}_{ab}$ yields the exact quadratic spatial-curvature density at $\mathbf{k} = (0,0,k)$:
$$
\mathcal{H}_R^{(2)} = \frac{k^2}{p^{3/2}}\left[\frac12(\delta E^1_1 - \delta E^2_2)^2 + \frac12(\delta E^1_2 + \delta E^2_1)^2 - \frac12(\delta E^3_3)^2\right]
\tag{4}
$$
(paired bilinearly between $+\mathbf{k}$ and $-\mathbf{k}$). Suite 1 of `verify.py` confirms across all 20 perturbation fields ($9\,\delta K^i_a$, $9\,\delta E^a_i$, $\delta\phi$, $\delta\pi$) that the classical constraints satisfy $\{\mathbb{G}, \mathbb{D}\} = 0$, $\{\mathbb{H}_{\mathrm{GR}}, \mathbb{G}\} = 0$, $\{\mathbb{H}_{\mathrm{GR}}, \mathbb{D}\} = \mathbb{H}_{\mathrm{GR}}[\delta N\partial_a\delta N^a]$, and $\{\mathbb{H}_{\mathrm{GR}}[N_1], \mathbb{H}_{\mathrm{GR}}[N_2]\} = \mathbb{D}\bigl[\frac{\bar N}{p}\partial^a(\delta N_2 - \delta N_1)\bigr]$ identically through total order two.

By axial $\mathrm{SO}(2)$ invariance around $\hat{\mathbf{k}} = \hat{\mathbf{e}}_3$, the 20 perturbation fields decouple into four sectors:
- **Scalar ($m=0$, parity-even):** $K_\perp = \frac12(\delta K^1_1 + \delta K^2_2)$, $K_L = \delta K^3_3$, $E_\perp = \frac12(\delta E^1_1 + \delta E^2_2)$, $E_L = \delta E^3_3$, $\delta\phi$, $\delta\pi$, with $\{K_\perp(\mathbf{k}), E_\perp(-\mathbf{k})\} = \kappa/2$, $\{K_L(\mathbf{k}), E_L(-\mathbf{k})\} = \kappa$, and scalar diffeomorphism $D_3 = \frac{ik}{\kappa}(2p K_\perp - c E_L) + ik\bar\pi\delta\phi$.
- **$m=0$ Antisymmetric Gauss:** $K_a = \frac12(\delta K^1_2 - \delta K^2_1)$, $E_a = \frac12(\delta E^1_2 - \delta E^2_1)$, with $G_3 = \frac{2}{\kappa}(p K_a + c E_a)$.
- **Vector + $m=\pm 1$ Gauss:** $(\delta K^1_3, \delta K^3_1, \delta E^3_1, \delta E^1_3)$ (and identically $1 \leftrightarrow 2$), with $G_2 = \frac{1}{\kappa}[p(\delta K^3_1 - \delta K^1_3) + c(\delta E^3_1 - \delta E^1_3)]$ and $D_1 = -\frac{ik}{\kappa}(p\delta K^3_1 + c\delta E^3_1)$.
- **Tensor ($m=\pm 2$):** symmetric traceless transverse $(K_+, K_\times, E_+, E_\times)$, or circular polarizations $\sigma = \pm 1$; all multipliers $(\delta N, \delta N^a, \delta\Lambda^i)$ vanish in $m=\pm 2$.

---

## 2. Direct Full-Connection Finite-Edge $\mathrm{SU}(2)$ Holonomy Insertion and Exact Second-Order Expansion

### 2.1 Definition of the Full-Connection Holonomy Insertions (Models I, II, and III)

For any $\mathfrak{su}(2)$-valued 1-form $B^i_a(x)\tau_i$ ($\tau_i = -\frac{i}{2}\sigma_i$, $\tau_i\tau_j = -\frac14\delta_{ij}\mathbf{1} + \frac12\epsilon_{ijk}\tau_k$, $\operatorname{Tr}(\tau_i\tau_j) = -\frac12\delta_{ij}$) with FLRW background $\bar B^i_a = \bar k\,\delta^i_a$, define the centered straight-edge holonomy of coordinate length $2\mu$ along unit direction $n \in S^2$:
$$
h_n[B](x) \equiv \mathcal{P}\exp\!\left(\int_{-\mu}^{\mu} B^i_b(x + s n)\,n^b\tau_i\,ds\right) \in \mathrm{SU}(2),
\qquad
\widetilde{B}^i_n(x) \equiv -\frac{1}{\mu}\operatorname{Tr}\!\bigl(\tau^i h_n[B](x)\bigr).
\tag{5}
$$
In the small-edge limit $\mu \to 0$, $h_n[B](x) = \mathbf{1} + 2\mu B^i_b(x)n^b\tau_i + O(\mu^2)$, so $\widetilde{B}^i_n(x) = B^i_b(x)n^b + O(\mu^2)$. Averaging over the unit sphere $S^2$ using $\langle n_a n^b\rangle_{S^2} = \frac13\delta^b_a$ yields the **$\mathrm{SO}(3)$-covariant** holonomy-regulated 1-form
$$
\widetilde{B}^i_a[B](x) \equiv 3\left\langle n_a\,\widetilde{B}^i_n(x)\right\rangle_{n\in S^2} = -\frac{3}{\mu}\left\langle n_a\operatorname{Tr}\!\bigl(\tau^i h_n[B](x)\bigr)\right\rangle_{n\in S^2}.
\tag{6}
$$
On the homogeneous background $\bar B^i_a = \bar k\,\delta^i_a$, $\bar h_n = e^{2\mu\bar k\tau_n} = \cos(\mu\bar k)\mathbf{1} + 2\sin(\mu\bar k)\tau_n$ for every $n \in S^2$, giving $\widetilde{B}^{i(0)}_a = \frac{\sin(\mu\bar k)}{\mu}\delta^i_a$ identically.

We insert (6) **directly** into the Lorentzian Hamiltonian constraint's own connection dependence (2) in two complementary models, and compare with the axis-aligned cubic lattice:
- **Model I (Full extrinsic-curvature holonomy):** Set $B^i_a = K^i_a = c\,\delta^i_a + \delta K^i_a$ ($\bar k = c$, edge length $2\mu(p)$ with $\mu = \bar\mu(p) = \lambda/\sqrt{p}$, or equivalently $\mu \to \bar\mu\gamma$ and $K \to \gamma K$) and substitute $K^i_a \to \widetilde{K}^i_a[K]$ directly into $\mathcal{H}_K = -2\frac{E^c_j E^d_k}{\sqrt{|\det E|}}\widetilde{K}^j_{[c}\widetilde{K}^k_{d]}$. We also evaluate the full-triad scheme $\mu(E) = \lambda(\det E)^{-1/6}$.
- **Model II (Full Ashtekar–Barbero connection holonomy):** Set $B^i_a = A^i_a = \Gamma^i_a(E) + \gamma K^i_a$ ($\bar k = \gamma c$, $A^{(1)} = \Gamma^{(1)}(E) + \gamma\delta K$, $A^{(2)} = \Gamma^{(2)}(E)$), form the holonomy-regulated extrinsic curvature
  $$
  \widetilde{K}^i_a[A, E] \equiv \frac{\widetilde{A}^i_a[A] - \Gamma^i_a(E)}{\gamma},
  \tag{7}
  $$
  which reduces to $g\,\delta^i_a = \frac{\sin(\mu\gamma c)}{\mu\gamma}\delta^i_a$ on the background and to $K^i_a + O(\mu^2)$ as $\mu \to 0$, and insert $\widetilde{K}^i_a[A, E]$ directly into $\mathcal{H}_K$.
- **Model III (Axis-aligned cubic-lattice holonomy):** Omit the $S^2$ average and define $\widetilde{K}^i_a = -\frac{1}{\mu}\operatorname{Tr}(\tau^i h_{\hat e_a}[K])$ along the three fiducial coordinate axes $\hat e_1, \hat e_2, \hat e_3$.

### 2.2 Exact Interaction-Picture Expansion Through Second Order

Write $B = \bar k\,\delta^i_a + B_1 + B_2 + O(\delta^3)$ and factor out the symmetric background half-holonomies:
$$
h_n[B](x) = e^{\mu\bar k\tau_n}\,Y_n(x)\,e^{\mu\bar k\tau_n}, \qquad
Y_n(x) = \mathbf{1} + \int_{-\mu}^{\mu} X_1(s)\,ds + \int_{-\mu}^{\mu} X_2(s)\,ds + \int_{-\mu}^{\mu} ds\int_{-\mu}^{s} dt\,X_1(s)X_1(t) + O(\delta^3),
\tag{8}
$$
where $X_j(s) = e^{-s\bar k\tau_n}(v_j^i(s)\tau_i)e^{s\bar k\tau_n}$ with $v_j^i(s) \equiv B_{j,b}^i(x+sn)n^b$. Decomposing $v^i = v_\parallel n^i + v_\perp^i$ ($v_\parallel = v\cdot n$, $v_\perp \perp n$), exact $\mathrm{SU}(2)$ Pauli-matrix algebra (verified in Suite 2 of `verify.py`) yields:
$$
e^{-s\bar k\tau_n}(v\cdot\tau)e^{s\bar k\tau_n} = v_\parallel\tau_n + \cos(s\bar k)\,\tau_{v_\perp} - \sin(s\bar k)\,\tau_{n\times v_\perp},
\tag{9}
$$
$$
e^{\mu\bar k\tau_n}\tau_n e^{\mu\bar k\tau_n} = -\frac12\sin(\mu\bar k)\,\mathbf{1} + \cos(\mu\bar k)\,\tau_n, \qquad
e^{\mu\bar k\tau_n}\tau_{e_\perp} e^{\mu\bar k\tau_n} = \tau_{e_\perp}\quad (e_\perp \perp n).
\tag{10}
$$
**Key structural observation:** Expanding $\mathcal{H}_K = -2\frac{E^c_j E^d_k}{\sqrt{|\det E|}}\widetilde{K}^j_{[c}\widetilde{K}^k_{d]}$ around $\bar E = p\mathbf{1}$, $\widetilde{K}^{(0)} = g\mathbf{1}$ gives
$$
\mathcal{H}_K = -6\sqrt{p}\,g^2
- 4\sqrt{p}\,g\,\operatorname{Tr}\widetilde{K}^{(1)} - \frac{g^2}{\sqrt{p}}\operatorname{Tr}\delta E
+ \sqrt{p}\Bigl[\operatorname{Tr}(\widetilde{K}^{(1)2}) - (\operatorname{Tr}\widetilde{K}^{(1)})^2 - 4g\,\operatorname{Tr}\widetilde{K}^{(2)}\Bigr]
+ \mathcal{H}_{EK}^{(2)} + \mathcal{H}_{EE}^{(2)} + O(\delta^3).
\tag{11}
$$
Crucially, the **second-order holonomy contribution multiplying the background factor $-4\sqrt{p}\,g$** enters exclusively through the trace $\operatorname{Tr}\widetilde{B}^{(2)} = \delta^a_i\widetilde{B}^{i(2)}_a = -\frac{3}{\mu}\langle\operatorname{Tr}(\tau_n e^{\mu\bar k\tau_n} Y_n^{(2)} e^{\mu\bar k\tau_n})\rangle_{S^2}$! By (9)–(10) and angle-addition simplification (verified identically in Suite 2), the ordered second-order kernel is exact in closed form:
$$
-\operatorname{Tr}\!\left(\tau_n e^{\mu\bar k\tau_n} X_1(s)X_1(t) e^{\mu\bar k\tau_n}\right)
= -\frac14\sin(\mu\bar k)\,v_\parallel(s)w_\parallel(t)
  -\frac14\sin\!\bigl((\mu - s + t)\bar k\bigr)\,\vec v_\perp(s)\cdot\vec w_\perp(t)
  +\frac14\cos\!\bigl((\mu - s + t)\bar k\bigr)\,(\vec v_\perp(s)\times\vec w_\perp(t))\cdot n.
\tag{12}
$$
For a Fourier mode pair $(\mathbf{k}, -\mathbf{k})$ with $q \equiv \mathbf{k}\cdot n = k n_3$, the first-order holonomy-regulated 1-form is exact to all orders in $q\mu$:
$$
\widetilde{B}^{i(1)}_n(\mathbf{k}) = f_\parallel(q)\,v_\parallel n^i + f_\perp(q)\,v_\perp^i - i f_{\mathrm{curl}}(q)\,(n\times v_\perp)^i,
\tag{13}
$$
where
$$
f_\parallel(q) = \cos(\mu\bar k)\operatorname{sinc}(q\mu), \qquad
f_\perp(q) = \frac{\operatorname{sinc}((q+\bar k)\mu) + \operatorname{sinc}((q-\bar k)\mu)}{2}, \qquad
f_{\mathrm{curl}}(q) = \frac{\operatorname{sinc}((q-\bar k)\mu) - \operatorname{sinc}((q+\bar k)\mu)}{2}.
\tag{14}
$$
The non-abelian path-ordering curl $-i f_{\mathrm{curl}}(q)(n\times v_\perp)$ is **real** in position space (odd in $q$, hence a first spatial derivative $\propto k$) and **even** under $n \to -n$ inside $n_a\widetilde{B}^{i(1)}_n$, so it survives $S^2$ averaging.

Similarly, in $\int d^3x\,\operatorname{Tr}\widetilde{B}^{(2)}(x)$, the triangular integral $\int_{-\mu}^{\mu}ds\int_{-\mu}^s dt\,e^{iq(s-t)}F(s-t) = \int_0^{2\mu}(2\mu - r)e^{iqr}F(r)\,dr$ yields exact closed-form kernels for all $q$:
$$
\operatorname{Tr}\widetilde{B}^{(2)}(\mathbf{k}, -\mathbf{k}) = 3\Bigl\langle J_\parallel(q)\,|v_\parallel|^2 + S_\perp(q)\,|\vec v_\perp|^2 + i C_{\mathrm{hel}}(q)\,(\vec v_\perp(\mathbf{k})\times\vec v_\perp(-\mathbf{k}))\cdot n\Bigr\rangle_{S^2} + \cos(\mu\bar k)\operatorname{Tr}B_2(\mathbf{k}, -\mathbf{k}),
\tag{15}
$$
with exact parallel kernel $J_\parallel(q) = -\frac{\mu}{2}\sin(\mu\bar k)\operatorname{sinc}^2(\mu q) = -\frac{\mu}{2}\sin(\mu\bar k) + \frac{\mu^3}{6}\sin(\mu\bar k)\,q^2 + O(q^4)$, and Taylor expansions (verified in Suite 2):
$$
S_\perp(q) = \frac{\bar k\mu\cos(\mu\bar k) - \sin(\mu\bar k)}{2\bar k^2\mu} - \frac{3\sin(\mu\bar k) - 3\bar k\mu\cos(\mu\bar k) - \bar k^2\mu^2\sin(\mu\bar k)}{2\bar k^4\mu}\,q^2 + O(q^4),
\qquad
C_{\mathrm{hel}}(q) = \frac{\sin(\mu\bar k) - \bar k\mu\cos(\mu\bar k)}{\bar k^3\mu}\,q + O(q^3).
\tag{16}
$$

### 2.3 Resulting Fixed Terms in $\mathcal{H}_{\mathfrak{g}}^{(0)}, \mathcal{H}_{\mathfrak{g}}^{(1)}, \mathcal{H}_{\mathfrak{g}}^{(2)}$

Substituting (13)–(16) into (11) fixes every coefficient uniquely (we display Model I with $g(c,p) = \sin(\mu c)/\mu$, $\theta = \mu c$, $\mathcal{H} = g g_c = \frac{\sin(2\theta)}{2\mu}$, $\Omega_0 = g_c^2 + g g_{cc} = \cos(2\theta)$; for Model II, replace $\mu \to \mu\gamma$ in the $K$-sector and include the explicit $\delta\Gamma, \Gamma^{(2)}$ terms derived below):

#### (a) Zeroth and First Order ($\mathcal{H}_{\mathfrak{g}}^{(0)}$ and $\mathcal{H}_{\mathfrak{g}}^{(1)}$)
- **Background:** $\mathcal{H}_{\mathfrak{g}}^{(0)} = -6\sqrt{p}\,g^2$.
- **Linear Hamiltonian:** Because $\delta^a_i\widetilde{K}^{i(1)}_a(\mathbf{k}) = 3\langle f_\parallel(q)\,v_\parallel\rangle_{S^2}$ (the curl term satisfies $n\cdot(n\times v_\perp) \equiv 0$, so even in Model II the scalar $\delta\Gamma_S$ drops out of $\operatorname{Tr}\widetilde{A}^{(1)}$ identically!), the linear constraint density is exact to all orders in $z \equiv k\mu$:
  $$
  \mathcal{H}_{\mathfrak{g}}^{(1)\,\mathrm{hol}}(\mathbf{k}) = -4\sqrt{p}\bigl(2 a_t^{\mathrm{hol}} K_\perp + a_l^{\mathrm{hol}} K_L\bigr) - \frac{g^2}{\sqrt{p}}(2 E_\perp + E_L) - \frac{2k^2}{\sqrt{p}} E_L,
  \tag{17}
  $$
  with exact closed-form nonpolynomial coefficients
  $$
  a_t^{\mathrm{hol}}(c,p;k) = \mathcal{H}\,w_\perp(k\mu), \qquad a_l^{\mathrm{hol}}(c,p;k) = \mathcal{H}\,w_L(k\mu),
  \tag{18}
  $$
  $$
  w_L(z) = \frac{3(\sin z - z\cos z)}{z^3} = 1 - \frac{z^2}{10} + \frac{z^4}{280} - \cdots, \qquad
  w_\perp(z) = \frac{3}{2}\!\left(\frac{\operatorname{Si}(z)}{z} - \frac{\sin z - z\cos z}{z^3}\right) = 1 - \frac{z^2}{30} + \frac{z^4}{1260} - \cdots.
  \tag{19}
  $$
  **Remarkable $O(k^0)$ cancellations:**
  1. At $k = 0$, $a_t^{\mathrm{hol}}(0) = a_l^{\mathrm{hol}}(0) = g\partial_c g = \mathcal{H}$ automatically ($\alpha_1 = 0$ without any counterterm!).
  2. If the $\bar\mu$-scheme edge length $\mu(E) = \lambda(\det E)^{-1/6} = \bar\mu(p)\bigl(1 - \frac{\operatorname{Tr}\delta E}{6p} + \cdots\bigr)$ is also perturbed inside $-6\sqrt{p}\,g(c,\mu(E))^2$, the first-order variation of $\mu(E)$ adds $+\frac{2g(c g_c - g)}{\sqrt{p}}\operatorname{Tr}\delta E$, shifting the coefficient of $\operatorname{Tr}\delta E/\sqrt{p}$ from $-g^2$ to $-(3g^2 - 2c\mathcal{H})$—so **$\alpha_2 = 0$ automatically as well** (verified in Suite 2f of `verify.py`)! Thus at $O(k^0)$, the entire linear constraint $\mathcal{H}_{\mathfrak{g}}^{(1)}$ emerges 100% anomaly-free with zero counterterms ($\alpha_1 = \alpha_2 = \alpha_3 = 0$).

#### (b) Second Order at $O(k^0)$ (Local Full-Connection Limit, Including $-4\sqrt{p}\,g\,\operatorname{Tr}\widetilde{K}^{(2)}$)
Evaluating $\operatorname{Tr}(\widetilde{K}^{(1)2}) - (\operatorname{Tr}\widetilde{K}^{(1)})^2 - 4g\operatorname{Tr}\widetilde{K}^{(2)}$ at $k=0$ on an arbitrary $3\times 3$ matrix $\delta K = \frac{T}{3}\mathbf{1} + S_{\mathrm{TF}} + A$ ($T = \delta K^b_b$, $S_{\mathrm{TF}}$ traceless symmetric, $A$ antisymmetric) gives fixed coefficients in the $\mathrm{SO}(3)$-invariant basis $c_{\mathrm{sq}}\delta K^a_b\delta K^b_a + c_{\mathrm{tr2}}(\delta K^b_b)^2 + c_{\mathrm{anti}}\operatorname{Tr}(A^T A)$:
$$
\begin{aligned}
c_{\mathrm{sq}}^{\mathrm{hol}}(0) &= -\frac{20c^2 g g_{cc} - 4c^2 g_c^2 + 18c g g_c - 39g^2}{25 c^2} = 1 + \frac{3}{5}\mu^2 c^2 - \frac{6}{25}\mu^4 c^4 + O(\mu^6),\\
c_{\mathrm{tr2}}^{\mathrm{hol}}(0) &= -\frac{10c^2 g g_{cc} + 18c^2 g_c^2 - 6c g g_c + 13g^2}{25 c^2} = -1 + \frac{17}{15}\mu^2 c^2 - \frac{82}{225}\mu^4 c^4 + O(\mu^6),\\
c_{\mathrm{anti}}^{\mathrm{hol}}(0) &= -\frac{4(5c^2 g g_{cc} - c^2 g_c^2 + 17c g g_c - 16g^2)}{25 c^2} = \frac{8}{5}\mu^2 c^2 - \frac{104}{225}\mu^4 c^4 + O(\mu^6).
\end{aligned}
\tag{20}
$$
On the scalar pair $(K_\perp, K_L)$, where $\mathcal{H}_{KK}^{(2)}/\sqrt{p} = c_{tt} K_\perp^2 + c_{tl} K_\perp K_L + c_{ll} K_L^2$ (single-mode convention; doubled for a $(+\mathbf{k}, -\mathbf{k})$ pair), we have $c_{tt}^{\mathrm{hol}}(0) = 2c_{\mathrm{sq}}^{\mathrm{hol}}(0) + 4c_{\mathrm{tr2}}^{\mathrm{hol}}(0)$, $c_{tl}^{\mathrm{hol}}(0) = 4c_{\mathrm{tr2}}^{\mathrm{hol}}(0)$, and
$$
c_{ll}^{\mathrm{hol}}(0) = c_{\mathrm{sq}}^{\mathrm{hol}}(0) + c_{\mathrm{tr2}}^{\mathrm{hol}}(0) = -\frac{2(15c^2 g g_{cc} + 7c^2 g_c^2 + 6c g g_c - 13g^2)}{25 c^2} = \frac{26}{15}\mu^2 c^2 - \frac{136}{225}\mu^4 c^4 + O(\mu^6).
\tag{21}
$$
**Exact algebraic miracle at $O(k^0)$ (Suite 2c):** Combining $\widetilde{K}^{(1)}\widetilde{K}^{(1)}$ with the second-order background-multiplied term $-4g\operatorname{Tr}\widetilde{K}^{(2)}$ yields identically, for **any** background holonomy function $g(c,p)$,
$$
c_{tl}^{\mathrm{hol}}(0) + 2c_{ll}^{\mathrm{hol}}(0) = -4\Omega_0, \qquad
c_{tt}^{\mathrm{hol}}(0) - c_{ll}^{\mathrm{hol}}(0) = -2\Omega_0, \qquad
c_{tt}^{\mathrm{hol}}(0) + c_{tl}^{\mathrm{hol}}(0) + c_{ll}^{\mathrm{hol}}(0) = -6\Omega_0,
\tag{22}
$$
while $c_{ll}^{\mathrm{hol}}(0) \ne 0$! Likewise, the fixed $\delta E\,\delta K$ cross term $\mathcal{H}_{EK}^{(2)} = p^{-1/2}[b_1\operatorname{Tr}(\delta E)\operatorname{Tr}(\delta K) + b_2\operatorname{Tr}(\delta E\,\delta K) + b_3\operatorname{Tr}(\delta E^T\delta K)]$ has
$$
b_1^{\mathrm{hol}}(0) = b_3^{\mathrm{hol}}(0) = -\frac{2g(c g_c - g)}{5c}, \qquad
b_2^{\mathrm{hol}}(0) = -\frac{2g(c g_c + 4g)}{5c},
\tag{23}
$$
generating new $\operatorname{Tr}(\delta E)\operatorname{Tr}(\delta K)$ and $\operatorname{Tr}(\delta E^T\delta K)$ contractions absent from classical GR ($b_1 = b_3 = 0, b_2 = -2c$).

#### (c) Second Order at Finite $k\mu > 0$ (Including Model II Spin-Connection Terms)
Retaining $O(k^2)$ from (13)–(16), the fixed scalar $(\delta K)^2$ coefficients acquire nonpolynomial $k\mu$-dependent shifts whose $O(k^2)$ terms are (Suite 2d):
$$
\begin{aligned}
\bigl[c_{tt}^{\mathrm{hol}} + c_{tl}^{\mathrm{hol}} + c_{ll}^{\mathrm{hol}}\bigr]_{k^2} &= +\frac{2}{3}\mu^2\cos(2\mu c) = +\frac{2}{3}\mu^2\Omega_0,\\
\bigl[c_{tl}^{\mathrm{hol}} + 2c_{ll}^{\mathrm{hol}}\bigr]_{k^2} &= \frac{4\mu\bigl[c\mu(13\cos(2\mu c) - 2) - \frac12\sin(2\mu c)\bigr]}{75 c} = \frac{8}{15}\mu^2 - \frac{304}{225}\mu^4 c^2 + O(\mu^6),\\
\bigl[c_{ll}^{\mathrm{hol}}\bigr]_{k^2} &= \frac{2\bigl[17\theta^4\cos(2\theta) - 8\theta^4 - 5\theta^3\sin(2\theta) + 10\theta^2\cos(2\theta) - 29\theta^2 - 41\theta\sin(2\theta) - \frac{101}{2}\cos(2\theta) + \frac{101}{2}\bigr]}{175 c^4\mu^2}\\
&= -\frac{488}{1575}c^2\mu^4 + O(\mu^6).
\end{aligned}
\tag{24}
$$

In **Model II** (full Ashtekar–Barbero connection $A = \Gamma(E) + \gamma K$), solving the torsion-free Cartan equation $\partial_{[a}e^i_{b]} + \epsilon^i{}_{jk}\Gamma^j_{[a}e^k_{b]} = 0$ to second order at $\mathbf{k}=(0,0,k)$ gives:
- **Scalar spin connection:** $\Gamma^{(1)1}_2 = -\Gamma^{(1)2}_1 = -\frac{ik}{2p}E_L$ and $\Gamma^{(2)1}_2 = -\Gamma^{(2)2}_1 = \frac{E_\perp\partial_z E_L}{2p^2}$ (both purely antisymmetric and traceless, $\operatorname{Tr}\Gamma^{(1)}_S = \operatorname{Tr}\Gamma^{(2)}_S = 0$). Inside $\mathcal{H}_K$, $\delta\Gamma_S$ generates fixed $O(k^2)$ scalar cross and triad terms:
  $$
  \Delta\mathcal{H}_{K,\mathrm{sc}}^{\Gamma}\big|_{k^2} = \sqrt{p}\,k^2\left[\frac{2c\mu^2}{3p}\bigl(1 - \tfrac{13}{50}\gamma^2 c^2\mu^2 + \cdots\bigr)(K_L - K_\perp)E_L + \frac{2c^2\mu^2}{3p^2}\bigl(1 - \tfrac{37}{120}\gamma^2 c^2\mu^2 + \cdots\bigr)E_L^2\right]
  \tag{25}
  $$
  (notice the cross term enters purely through $(K_L - K_\perp)E_L$!).
- **Tensor spin connection (circular polarizations $\sigma = \pm 1$, $E_{\mathrm{TT}} = -\frac{p}{2}h_\sigma e_\sigma$):** $\Gamma^{(1)}_T(\mathbf{k}) = -\frac{\sigma k}{p}E_{\mathrm{TT}}(\mathbf{k}) = +\frac{\sigma k}{2}h_\sigma e_\sigma$, and $\operatorname{Tr}\Gamma^{(2)}_T = \frac{-E_+\partial_z E_\times + E_\times\partial_z E_+}{p^2} = \frac{2\sigma k}{p^2}|E_\sigma|^2$ is **nonzero** and enters $\operatorname{Tr}\widetilde{K}^{(2)} = \gamma^{-1}[\operatorname{Tr}\widetilde{A}^{(2)} - \operatorname{Tr}\Gamma^{(2)}_T]$ multiplied by $(\cos(\mu\gamma c) - 1)/\gamma$! Writing the resulting tensor Hamiltonian in conformal time ($N = \sqrt{p}$) as
  $$
  H_T^{(\sigma)} = \frac{1}{2\kappa}\left(p\,A_K^{(\sigma)} |K_\sigma|^2 + B_{KE}^{(\sigma)}\operatorname{Re}(K_\sigma^* E_\sigma) + \frac{C_E^{(\sigma)}}{p}|E_\sigma|^2\right),
  \tag{26}
  $$
  the exact fixed tensor kinetic coefficient in Model II (verified in Suite 2g) is
  $$
  A_K^{(\sigma)}(c,p;k) = \left(1 + \frac{3}{5}\gamma^2 c^2\mu^2 - \frac{6}{25}\gamma^4 c^4\mu^4\right) + \sigma k\left(-\frac{2}{5}\gamma c\mu^2 + \frac{28}{225}\gamma^3 c^3\mu^4\right) + k^2\left(-\frac{1}{15}\mu^2 + \frac{46}{1575}\gamma^2 c^2\mu^4\right) + O(k^3, \mu^6),
  \tag{27}
  $$
  together with fixed $\delta\Gamma_T$- and $\Gamma^{(2)}_T$-induced shifts in $B_{KE}^{(\sigma)}$ and $C_E^{(\sigma)}$ starting at $O(\sigma k c^2\gamma\mu^2)$ and $O(k^2 c^2\mu^2)$.

#### (d) Comparison with Model III (Axis-Aligned Cubic Lattice)
For axis-aligned holonomies $\widetilde{K}^i_a = -\frac{1}{\mu}\operatorname{Tr}(\tau^i h_{\hat e_a}[K])$ along $\hat e_1, \hat e_2, \hat e_3$, even at $k=0$ the diagonal elements $\delta K^a_a$ get $\cos(\mu c)$ while off-diagonal $\delta K^i_a$ ($i\ne a$) get $\operatorname{sinc}(\mu c)$, producing in $\mathcal{H}_K^{(2)}/\sqrt{p}$ an explicit $\mathrm{SO}(3)$-breaking term $c_{\mathrm{diag}}\sum_{a=1}^3(\delta K^a_a)^2$ with fixed coefficient (Suite 2e)
$$
c_{\mathrm{diag}} = -\frac{2c^2 g g_{cc} - c^2 g_c^2 - 2c g g_c + 3g^2}{c^2} = \frac{2}{3}c^2\mu^2 - \frac{1}{5}c^4\mu^4 + O(\mu^6).
\tag{28}
$$
For a general wavevector $\mathbf{k}$, $\{c_{\mathrm{diag}}\sum_a(\delta K^a_a)^2, \mathbb{D}[\delta N^b]\}$ produces $-2ic\,c_{\mathrm{diag}}\sum_a k_a\delta N^a\delta K^a_a$, which violates rotational covariance and cannot be canceled by any $\mathrm{SO}(3)$-covariant counterterm. This motivates using the rotationally covariant insertion (6).

---

## 3. Exact Solution of the Anomaly-Freedom Conditions Across All Four Sectors

We now solve the complete off-shell constraint algebra
$$
\{\mathbb{G}, \mathbb{D}\} = 0, \qquad \{\mathbb{H}, \mathbb{G}\} = 0, \qquad \{\mathbb{H}, \mathbb{D}\} = \mathbb{H}[\delta N\partial_a\delta N^a], \qquad \{\mathbb{H}[N_1], \mathbb{H}[N_2]\} = \Omega_s(c,p;k)\,\mathbb{D}\!\left[\frac{\bar N}{p}\partial^a(\delta N_2 - \delta N_1)\right]
\tag{29}
$$
for the general $\mathrm{SO}(3)$-covariant $k$-dependent linear and quadratic Hamiltonian containing the fixed terms of Section 2 plus counterterms.

### 3.1 Tensor, Vector, and Gauss Sectors

1. **Tensor sector ($m=\pm 2$):** Because $\delta N, \delta N^a, \delta\Lambda^i$ have $m \in \{0, \pm 1\}$, every $m=\pm 2$ term in $\mathcal{H}^{(2)}$ commutes identically with $\mathbb{G}, \mathbb{D}, \mathcal{H}^{(1)}$. Hence **all** fixed tensor coefficients (27) from Models I and II satisfy (29) with **zero** tensor counterterms.
2. **Gauss sector ($m=0$ antisymmetric):** Computing $\{\mathbb{H}_{\mathrm{hol}}, \mathbb{G}_3\}$ directly on the raw full-connection holonomy insertion (20), (23) shows that the $\delta K_a$ anomaly cancels **identically without counterterms** ($m_A^{\mathrm{hol}} = 4g^2/c$ matches the exact Gauss condition $m_A = -2c c_A^{\mathrm{hol}} + 4g g_c$!), while the $\delta E_a$ anomaly is solely $2\bar N\sqrt{p}\,g(\partial_p g)\,\delta E_a\delta\Lambda^3/\kappa$ (vanishing automatically in the $\mu_0$-scheme $\partial_p g = 0$, and uniquely canceled in the $\bar\mu$-scheme by adjusting $e_A$ via $\Delta e_A = -4p g\partial_p g$).
3. **Vector + $m=\pm 1$ Gauss sector:** Parameterizing the most general $k$-dependent vector quadratic Hamiltonian by its 10 coefficients $(vK_{12}, vK_{11}, vK_{22}, vM_{13,31}, vM_{31,13}, vM_{13,13}, vM_{31,31}, vE_{12}, vE_{11}, vE_{22})$, solving $\{\mathbb{H}, \mathbb{G}_2\} = 0$ and $\{\mathbb{H}, \mathbb{D}_1\} = 0$ (Suite 3a of `verify.py`) yields a unique purely gravitational solution for **arbitrary** fixed holonomy coefficients $(vK_{12}, vK_{11}, vK_{22})$:
   $$
   vM_{13,13} = 2c\,vK_{11}, \quad vM_{31,31} = 2c\,vK_{22}, \quad vM_{13,31} = vM_{31,13} = c\,vK_{12} - 4\mathcal{H},
   $$
   $$
   vE_{11} = c^2 vK_{11}, \quad vE_{22} = c^2 vK_{22}, \quad vE_{12} = c^2 vK_{12} - 4c\mathcal{H} + 4pg\partial_p g + g^2.
   \tag{30}
   $$
   The vector sector closes identically for every $k$ and has zero physical degrees of freedom once $G_2 = D_1 = 0$ are imposed.

### 3.2 Complete 15-Equation Scalar Anomaly System

In the $m=0$ scalar sector at arbitrary wavevector $k$, parameterize the gravitational linear and quadratic densities in full generality as
$$
\mathcal{H}_{\mathfrak{g}}^{(1)} = -4\sqrt{p}\bigl(2 a_t K_\perp + a_l K_L\bigr) - \frac{1}{\sqrt{p}}\bigl(2 b_t E_\perp + b_l E_L\bigr),
\tag{31}
$$
$$
\mathcal{H}_{\mathfrak{g}}^{(2)} = \sqrt{p}\bigl(c_{tt} K_\perp^2 + c_{tl} K_\perp K_L + c_{ll} K_L^2\bigr) + \frac{1}{\sqrt{p}}\bigl(m_{tt} K_\perp E_\perp + m_{tl} K_\perp E_L + m_{lt} K_L E_\perp + m_{ll} K_L E_L\bigr) + \frac{1}{p^{3/2}}\bigl(e_{tt} E_\perp^2 + e_{tl} E_\perp E_L + e_{ll} E_L^2\bigr),
\tag{32}
$$
coupled to the classical scalar-field Hamiltonian with deformed gradient term $\frac12\sqrt{p}\,\Omega_s(c,p;k)\,k^2|\delta\phi|^2$.

Computing $\{\mathbb{H}, \mathbb{D}_3\} - \mathbb{H}[\delta N\partial_z\delta N^z]$ and $\{\mathbb{H}[N_1], \mathbb{H}[N_2]\} - \Omega_s\mathbb{D}_3[\frac{\bar N}{p}\partial^z(\delta N_2 - \delta N_1)]$ yields **15 exact anomaly equations**:

1. **Five $\{\mathbb{H}, \mathbb{D}_3\}$ equations:**
   $$
   b_t = 3g^2 - 2c a_l, \quad m_{tt} = -c c_{tl} - 8\mathcal{H}, \quad m_{lt} = -2c c_{ll}, \quad e_{tt} = c^2 c_{ll}, \quad e_{tl} = -c m_{ll} - 4pg\partial_p g - g^2.
   \tag{33}
   $$
2. **Six matter-coupled $\{\mathbb{H}, \mathbb{H}\}$ equations (from $V'$, $\bar\pi$, $V$, $\bar\pi^2$):**
   $$
   2 a_t + a_l = 3\mathcal{H}, \qquad
   c_{tl} + 2c_{tt} + 8\partial_c a_t = 0, \qquad
   2c_{ll} + c_{tl} + 4\partial_c a_l = 0,
   \tag{34}
   $$
   $$
   m_{lt} + m_{tt} + 4a_l - 4\mathcal{H} + 2\partial_c b_t = 0, \qquad
   m_{ll} + m_{tl} - 2a_l + 4a_t - 2\mathcal{H} + \partial_c b_l = 0.
   \tag{35}
   $$
   *Note on matter-gravity counterterms:* We also checked allowing all 11 possible $k$-dependent matter-gravity cross terms in $\mathcal{H}^{(2)}$ ($K\delta\phi, K\delta\pi, E\delta\phi, E\delta\pi, \delta\phi\delta\pi, \delta\phi^2, \delta\pi^2$). Solving $\{\Delta\mathcal{H}^{(2)}, \mathbb{D}_3\} = 0$ and $\{\mathbb{H}, \mathbb{H}\} = \Omega_s\mathbb{D}_3$ shows that the coefficients $x_{K_\perp\phi}, x_{E_\perp\phi}$ acquire a $1/\bar\pi$ singularity multiplying $V(\bar\phi)(c_{tl}+2c_{tt}+8\partial_c a_t)$ and $V(\bar\phi)(2c_{ll}+c_{tl}+4\partial_c a_l)$, while the $V$ vs. $\bar\pi^2$ equations on $E_L\delta N$ still subtract to $4(2a_t + a_l - 3\mathcal{H}) = 0$. Thus demanding regularity at scalar turnarounds ($\bar\pi = 0$) and $V(\bar\phi)$-independent gravitational counterterms strictly forces (34) even when matter-gravity counterterms in $\mathcal{H}^{(2)}$ are permitted.
3. **Four pure-gravity $\{\mathbb{H}, \mathbb{H}\}$ equations ($G_1, G_2, G_3, G_4$ on $K_\perp, K_L, E_\perp, E_L$):**
   Writing
   $$
   a_l = \mathcal{H} + \delta a(c,p;k), \qquad a_t = \mathcal{H} - \frac12\delta a(c,p;k), \qquad b_l = b_t + 2k^2 B_3(c,p;k),
   \tag{36}
   $$
   where $\delta a = \frac23(a_l - a_t)$ encodes the anisotropic finite-edge splitting in $\mathcal{H}_{\mathfrak{g}}^{(1)}$ and $B_3$ is the spatial-curvature multiplier (classically $B_3 = 1$), equations (33)–(35) are **automatically mutually compatible** (the first equation of (35) vanishes identically upon substituting (33)–(34)!), yielding:
   $$
   c_{tl} = -2c_{ll} - 4\Omega_0 - 4\partial_c\delta a, \qquad c_{tt} = c_{ll} - 2\Omega_0 + 4\partial_c\delta a,
   \tag{37}
   $$
   $$
   m_{tt} = 2c c_{ll} + 4c\Omega_0 + 4c\partial_c\delta a - 8\mathcal{H}, \qquad m_{lt} = -2c c_{ll}, \qquad m_{tl} = -m_{ll} + 4\delta a - \partial_c b_l, \qquad e_{tt} = c^2 c_{ll}.
   \tag{38}
   $$
   Remarkably, eliminating $m_{ll}$ between the pure-gravity equations $G_2$ and $G_3$ yields the **exact algebraic identity** $c\,G_2 + G_3 \equiv 0$! Under the standard $\bar\mu$-scheme condition $g - 2p\partial_p g - c\partial_c g = 0$ (which eliminates the $O(k^0)$ anomaly in $\Omega_s$ when $\delta a = 0$ and $B_3 = 1$, matching `1111.3535`/`2409.06441`), the remaining three equations $G_1, G_2, G_4$ uniquely determine $m_{ll}, e_{ll}$, and the structure function $\Omega_s(c,p;k)$ for **arbitrary** $(c_{ll}(c,p;k), \delta a(c,p;k), B_3(c,p;k))$! For $B_3 = 1$:
   $$
   \Omega_s(c,p;k) = \Omega_0 + \partial_c\delta a + \frac{3}{k^2}\Bigl[\delta a\,\mathcal{H} + (\delta a)^2 + c\bigl(\mathcal{H}\partial_c\delta a - \Omega_0\delta a\bigr)\Bigr],
   \tag{39}
   $$
   and $m_{ll}, e_{ll}$ decompose cleanly as seed + $\delta a$-terms + the exact $c_{ll}$-dependent pieces
   $$
   m_{ll}\big|_{c_{ll}} = 2\,\frac{c a_t + k^2/2}{a_l}\,c_{ll}, \qquad
   e_{ll}\big|_{c_{ll}} = \left(\frac{c a_t + k^2/2}{a_l}\right)^2 c_{ll}.
   \tag{40}
   $$

### 3.3 Exact Implications for the Full-Connection Holonomy Insertion and Counterterm Classes

Applying Theorem (33)–(40) directly to our fixed full-connection holonomy coefficients (18)–(25) gives four sharp conclusions:

1. **No closure without counterterms:** Even at $k=0$, raw $b_1^{\mathrm{hol}}, b_3^{\mathrm{hol}}$ in (23) violate (33), and nonzero $c_{ll}^{\mathrm{hol}}(0)$ requires $m_{ll}\supset c_{ll}^{\mathrm{hol}}(0)\frac{k^2}{\mathcal{H}}$ and $e_{ll}\supset c_{ll}^{\mathrm{hol}}(0)\frac{k^4}{4\mathcal{H}^2}$ from (40). At $k > 0$, raw $2a_t^{\mathrm{hol}} + a_l^{\mathrm{hol}} = 3\mathcal{H}\frac{\operatorname{Si}(k\mu)}{k\mu} \ne 3\mathcal{H}$ and (24) also violate (34).
2. **Failure of local 2-derivative background-only counterterms:** In the standard Cailleteau–De Sousa–Barrau–Martineau ansatz (`1111.3535`, `2409.06441`), $\mathcal{H}_{\mathfrak{g}}^{(2)}$ contains at most two spatial derivatives ($(\partial\delta E)^2$, no $k^2 \delta K \delta E$ or $k^4 (\delta E)^2$). By (40), forbidding $k^2 \delta K \delta E$ and $k^4 (\delta E)^2$ counterterms **forces $c_{ll} = 0$**: at $k=0$ this forces counterterms to subtract $c_{ll}^{\mathrm{hol}}(0)$ out of $(\delta K)^2$ and completely absorb the local full-connection modification back into the background-only seed, while at finite $k\mu > 0$ no finite-derivative local counterterms (whether background-only $\alpha_i(c,p)$ or local full-phase-space $\alpha_i(K,E)$ as in `2506.14308`) can absorb the nonpolynomial $k\mu$-dependence of (18)–(19) and (24).
3. **Exact purely gravitational closure preserving fixed full-connection holonomy terms (two canonical branches):**
   Allowing higher-spatial-derivative / finite-range purely gravitational counterterms (zero matter counterterms except $\Omega_s$ on $(\nabla\delta\phi)^2$) closes all brackets identically (verified to zero in Suite 3b of `verify.py`):
   - **Branch 1 (Fixed $c_{ll} = c_{ll}^{\mathrm{hol}}(c,p;k)$, $\delta a = 0$, $B_3 = 1$):**
     At $O(k^0)$, **zero $(\delta K)^2$ counterterm is needed** thanks to the exact identity (22); at $O(k^2, k^4, \dots)$, minimal gravitational counterterms restore the trace relation $2a_t + a_l = 3\mathcal{H}$ and the two combinations (37) while keeping the entire fixed $c_{ll}^{\mathrm{hol}}(c,p;k)$ untouched. The hypersurface-deformation structure function remains $\Omega_s = \Omega_0 = \cos(2\bar\mu\gamma c)$, and the $c_{ll}^{\mathrm{hol}}$-part of $\mathcal{H}_{\mathfrak{g}}^{(2)}$ completes uniquely into a **perfect square** of a purely gravitational gauge-invariant variable:
     $$
     \Delta\mathcal{H}_{\mathfrak{g}}^{(2)}\big|_{c_{ll}} = \frac{c_{ll}^{\mathrm{hol}}(c,p;k)}{p^{3/2}}\,|\mathcal{Q}_s|^2, \qquad
     \mathcal{Q}_s \equiv p(K_L - K_\perp) - c\,E_\perp + \left(c + \frac{k^2}{2\mathcal{H}}\right) E_L.
     \tag{41}
     $$
   - **Branch 2 (Fixed $c_{ll} = c_{ll}^{\mathrm{hol}}(c,p;k)$ and fixed finite-edge anisotropy $\delta a = \delta a^{\mathrm{hol}}(c,p;k) \equiv \frac23(a_l^{\mathrm{hol}} - a_t^{\mathrm{hol}}) = -\frac{2}{45}k^2\bar\mu^2\mathcal{H} + O(k^4\bar\mu^4)$, $B_3 = 1$):**
     Preserving both $c_{ll}^{\mathrm{hol}}$ and the finite-edge anisotropic splitting $\delta a^{\mathrm{hol}}$ in $\mathcal{H}_{\mathfrak{g}}^{(1)}$ (while restoring only the trace $2a_t + a_l = 3\mathcal{H}$) yields an **exact wavenumber-dependent deformation of the hypersurface-deformation algebra** via (39)! Plugging $\delta a^{\mathrm{hol}} = -\frac{2}{45}k^2(\lambda^2/p)\mathcal{H}$ into (39) with $\bar\mu = \lambda/\sqrt{p}$ (verified in Suite 3b) gives:
     $$
     \Omega_s(c,p;k) = \left(1 - \frac{32}{15}\sin^2\theta + \frac{2}{15}\sin^4\theta\right) + k^2\bar\mu^2\left(-\frac{2}{45} + \frac{64}{675}\sin^2\theta - \frac{4}{675}\sin^4\theta\right) + O(k^4\bar\mu^4)
     \tag{42}
     $$
     (with $\theta = \bar\mu c$ in Model I, $\bar\mu\gamma c$ in Model II). Note that the $O(1/k^2)$ bracket factor in (39) converts the $O(k^2\bar\mu^2)$ anisotropy $\delta a^{\mathrm{hol}}$ into an **$O(k^0)$ shift** of $\Omega_s$ away from $\cos(2\theta) = 1 - 2\sin^2\theta$ (still approaching $1$ as $\theta \to 0$ and $-1$ at the bounce $\theta = \pi/2$, but shifting the signature-change surface $\Omega_s = 0$!), plus explicit $O(k^2\bar\mu^2)$ spatial dispersion.

---

## 4. Exact Physical Perturbation Equations (Scalar and Tensor Modes)

### 4.1 Exact Scalar Reduction and Modified Mukhanov–Sasaki Equation

For general $(\delta a(c,p;k), c_{ll}(c,p;k))$ with $B_3 = 1$, define the generalized curvature perturbation and purely gravitational momentum variable:
$$
\mathcal{R}_{\delta a} \equiv \frac{E_L}{2p} - \frac{p a_l}{\bar\pi}\,\delta\phi, \qquad
\mathcal{Q}_{\delta a} \equiv p(K_L - K_\perp) - c\,E_\perp + \frac{c a_t + k^2/2}{a_l}\,E_L, \qquad
\Pi_{\delta a} \equiv -\frac{2}{\kappa}\,\mathcal{Q}_{\delta a}.
\tag{43}
$$
Suite 4 of `verify.py` verifies **off-shell** (for arbitrary background matter $\bar\pi, V, V'$) that
$$
\{\mathcal{R}_{\delta a}, \mathbb{D}_3\} = \{\mathcal{R}_{\delta a}, \mathbb{H}^{(1)}\} = \{\mathcal{Q}_{\delta a}, \mathbb{D}_3\} = \{\mathcal{Q}_{\delta a}, \mathbb{H}^{(1)}\} = 0, \qquad \{\mathcal{R}_{\delta a}, \Pi_{\delta a}\} = 1.
\tag{44}
$$
Computing the conformal-time ($\bar N = \sqrt{p}$) evolution on the constraint surface ($\mathcal{H}^{(0)} = 0$, $\mathcal{H}^{(1)} = 0$, $D_3 = 0$) with $z_{\delta a}^2 \equiv \bar\pi^2 / (p a_l^2) = p v^2 / a_l^2$ yields the **exact symplectic reduced Hamilton equations** (verified identically to zero in Suite 4):
$$
\begin{aligned}
\mathcal{R}_{\delta a}' &= \left(\frac{1}{z_{\delta a}^2} + \frac{\kappa\,c_{ll}(c,p;k)}{4p}\right)\Pi_{\delta a} + B_{\delta a}\,\mathcal{R}_{\delta a},\\
\Pi_{\delta a}' &= -B_{\delta a}\,\Pi_{\delta a} - z_{\delta a}^2\,\Omega_s(c,p;k)\,k^2\,\mathcal{R}_{\delta a},
\end{aligned}
\qquad
B_{\delta a} \equiv \frac{\mathcal{H}}{a_l}\bigl(c\,\partial_c\delta a + 2p\,\partial_p\delta a - \delta a\bigr).
\tag{45}
$$

In **Branch 1** ($\delta a = 0$, $a_l = \mathcal{H}$, $z_{\delta a} = z_s = a v/\mathcal{H}$, $B_{\delta a} = 0$, $\Omega_s = \Omega_0$), $\mathcal{Q}_s = -\frac{\kappa}{2}\Pi_{\mathcal{R}}$ is identically proportional to the canonical Mukhanov–Sasaki momentum, and (45) collapses to the **exact modified Mukhanov–Sasaki equation**:
$$
\boxed{\quad
\bigl(Z_s^2(c,p;k)\,\mathcal{R}_k'\bigr)' + z_s^2\,\Omega_0\,k^2\,\mathcal{R}_k = 0,
\qquad
Z_s^2(c,p;k) \equiv \frac{z_s^2}{1 + \dfrac{\kappa\,v^2}{4\mathcal{H}^2}\,c_{ll}^{\mathrm{hol}}(c,p;k)}.
\quad}
\tag{46}
$$
In this equation there are **no free parameters**: $c_{ll}^{\mathrm{hol}}(c,p;k) = \frac{26}{15}\bar\mu^2\gamma^2 c^2 - \frac{136}{225}\bar\mu^4\gamma^4 c^4 - \frac{488}{1575}k^2\bar\mu^4\gamma^2 c^2 + \cdots$ is strictly fixed by the full-connection holonomy insertion (21), (24). Notice that $\frac{\kappa v^2}{4\mathcal{H}^2} = \frac{1}{2}\epsilon_H$ in low-curvature slow-roll inflation and reaches $O(1)$ near the bounce, modifying both the effective scalar propagation speed $c_{s,\mathrm{eff}}^2 = (1 + \frac{\kappa v^2}{4\mathcal{H}^2}c_{ll}^{\mathrm{hol}})\Omega_0$ and the pump-field friction $Z_s'/Z_s$ across all wavenumbers $k$. In **Branch 2** ($\delta a = \delta a^{\mathrm{hol}} \ne 0$), $B_{\delta a} = -2\mathcal{H}\delta a^{\mathrm{hol}}/a_l + O(k^4)$ and the $k$-dependent $\Omega_s(c,p;k)$ in (42) enter (45) as well.

### 4.2 Exact Tensor Perturbation Equations (Models I and II)

Using unit-norm circular polarization tensors $e_\sigma$ ($\sigma = \pm 1$) with $E_{\mathrm{TT}} = -\frac{p}{2}h_\sigma e_\sigma$, $M = \frac{p}{4\kappa}$, and canonical momentum $\Pi_\sigma = M(2 K_\sigma - c h_\sigma)$ ($\{h_\sigma, \Pi_\sigma\} = 1$), the background-only deformed seed (`1206.6736`) has conformal-time Hamiltonian
$$
H_{T,\mathrm{seed}}^{(\sigma)} = \frac{\Omega_0}{2M}\Pi_\sigma^2 + \frac{M k^2}{2} h_\sigma^2.
\tag{47}
$$
Writing the exact fixed deviations of Model I or Model II from the seed tensor coefficients as $\Delta A_K^{(\sigma)} \equiv A_K^{(\sigma)} - \Omega_0$, $\Delta B_{KE}^{(\sigma)} \equiv B_{KE}^{(\sigma)} + 2(2\mathcal{H} - c\Omega_0)$, and $\Delta C_E^{(\sigma)} \equiv C_{E,\mathrm{grav}}^{(\sigma)} - [k^2 + (3g^2 - 6c\mathcal{H} + 2c^2\Omega_0)/2]$, the exact conformal-time tensor Hamiltonian (Suite 4 of `verify.py`) is
$$
H_T^{(\sigma)} = H_{T,\mathrm{seed}}^{(\sigma)} + \frac{1}{2}\left[\frac{4\kappa}{p}\Delta A_K^{(\sigma)}\,\Pi_\sigma^2 + \bigl(2c\Delta A_K^{(\sigma)} - \Delta B_{KE}^{(\sigma)}\bigr) h_\sigma\Pi_\sigma + \frac{p}{4\kappa}\bigl(c^2\Delta A_K^{(\sigma)} - c\Delta B_{KE}^{(\sigma)} + \Delta C_E^{(\sigma)}\bigr) h_\sigma^2\right].
\tag{48}
$$
Even at $k=0$, $\Delta A_K^{(\sigma)}(0) = c_{\mathrm{sq}}^{\mathrm{hol}}(0) - \Omega_0 = \frac{13}{5}\bar\mu^2\gamma^2 c^2 + O(\bar\mu^4) \ne 0$, directly shifting the tensor propagation speed and kinetic normalization away from $\Omega_0$. At finite $k\mu > 0$, Model II adds both $O(\sigma k)$ chiral birefringence (27) (which vanishes if one parity-averages $A_\pm = \Gamma \pm \gamma K$) and $O(k^2\mu^2)$ dispersion modifications.

---

## 5. Primordial Power Spectra, Unabsorbability, and Counterterm-Class Qualification

For any fixed background trajectory on a regular interval ($\Omega_s > 0$, $v \ne 0$) and common incoming canonical covariance $C_{\mathrm{in}}(k)$ for $X_k = (\mathcal{R}_k, \Pi_{\mathcal{R},k})^T$ or $(h_{\sigma,k}, \Pi_{\sigma,k})^T$, the Hamiltonian systems (45)–(46) and (48) generate symplectic fundamental transfer matrices $U_k$ ($U_k^T J U_k = J$) yielding dimensionless power spectra $\mathcal{P}(k) = \frac{k^3}{2\pi^2}[U_k C_{\mathrm{in}}(k) U_k^T]_{11}$.

1. **Unabsorbability in standard local counterterms:** Neither the Branch-1/Branch-2 scalar modifications ($c_{ll}^{\mathrm{hol}}(c,p;k)$, $\delta a^{\mathrm{hol}}(c,p;k)$, $\Omega_s(c,p;k)$) nor the finite-$k\mu$ tensor modifications (27), (48) can be absorbed into the standard 2-derivative local background counterterms $\alpha_i(c,p), \beta_j(c,p)$ of `1111.3535`/`2409.06441`, nor into finite-derivative local full-phase-space counterterms of `2506.14308`. Already at leading order $O(\bar\mu^2\gamma^2 c^2)$, $Z_s^2 \ne z_s^2$ (with $c_{ll}^{\mathrm{hol}}(0) = \frac{26}{15}\bar\mu^2\gamma^2 c^2$) and $A_K^{(\sigma)}(0) = 1 + \frac{3}{5}\bar\mu^2\gamma^2 c^2 \ne \Omega_0 = 1 - 2\bar\mu^2\gamma^2 c^2$ modify both the scalar and tensor transfer matrices and power spectra whenever $\bar\mu\gamma c$ is non-negligible (and at $O(k^2\bar\mu^2)$ for sub-Planckian UV modes).
2. **Exact qualification regarding unrestricted higher-derivative counterterms:** Because the anomaly equations (33)–(40) are linear in $c_{ll}(c,p;k)$ and impose no constraint on $m=\pm 2$ tensor functionals, **any** multiple $\frac{f(c,p;k)}{p^{3/2}}|\mathcal{Q}_s|^2$ and any symmetric $m=\pm 2$ quadratic tensor functional are homogeneous solutions of the linear-order anomaly conditions. Consequently:
   - If the counterterm class is restricted to minimal anomaly-canceling counterterms (canceling only the actual anomalies without adding homogeneous gauge-invariant invariants to erase $c_{ll}^{\mathrm{hol}}$ or $A_K^{\mathrm{hol}}$), then **both** scalar and tensor spectra carry explicit, coefficient-fixed full-connection holonomy imprints.
   - If **arbitrary** higher-derivative / finite-range counterterms are permitted without a physical matching rule from full LQG, one can add $-\frac{c_{ll}^{\mathrm{hol}}}{p^{3/2}}|\mathcal{Q}_s|^2$ and $-\Delta H_T^{(\sigma)}$ while preserving first-class closure and the classical limit, recovering the background-only seed spectra.

This establishes a complete, exact answer to PC-16220 at linear cosmological perturbation order (no all-orders nonlinear completion or unique bounce initial-state selection rule is assumed).

---

## Verified References

1. M. De Sousa, A. Barrau, and K. Martineau, *Anomaly freedom in effective Loop Quantum Cosmology: pedagogical summary and generalized holonomy corrections*, https://arxiv.org/abs/2409.06441 (Phys. Rev. D 111, 066006, 2025).
2. M. De Sousa, A. Barrau, and K. Martineau, *Anomaly freedom in effective Loop Quantum Cosmology refined: extended functional dependence of the counterterms*, https://arxiv.org/abs/2506.14308 (Phys. Rev. D 112, 084049, 2025).
3. J.-P. Wu, M. Bojowald, and Y. Ma, *Anomaly freedom in perturbative models of Euclidean loop quantum gravity*, https://arxiv.org/abs/1809.04465 (Phys. Rev. D 98, 106009, 2018).
4. T. Cailleteau, J. Mielczarek, A. Barrau, and J. Grain, *Anomaly-free scalar perturbations with holonomy corrections in loop quantum cosmology*, https://arxiv.org/abs/1111.3535 (Class. Quantum Grav. 29, 095010, 2012).
5. T. Cailleteau, A. Barrau, J. Grain, and F. Vidotto, *Consistency of holonomy-corrected scalar, vector and tensor perturbations in Loop Quantum Cosmology*, https://arxiv.org/abs/1206.6736 (Phys. Rev. D 86, 087301, 2012).

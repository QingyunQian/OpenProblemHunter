# Local-field Reduced MHD with intermediate-band separation and closed pressure estimates

Use magnetic velocity units and equal diffusivities ($\nu = \eta$; the ideal inertial-range statement follows by setting $\nu = 0$). Let $z^\pm = u \pm b$ be smooth incompressible Elsässer fields ($\nabla \cdot z^\pm = 0$) satisfying
$$(\partial_t + z^\mp \cdot \nabla) z^\pm = -\nabla p_{\mathrm{tot}} + f^\pm + \nu \Delta_x z^\pm, \qquad -\Delta_x p_{\mathrm{tot}} = \partial_j \partial_k (z^+_j z^-_k),$$
where $p_{\mathrm{tot}} = p/\rho_0 + |b|^2/2$ and the forcing is solenoidal ($\nabla \cdot f^\pm = 0$; any irrotational part is absorbed identically into $p_{\mathrm{tot}}$). No smallness of the outer field relative to its global spatial average is assumed. Work on regular patches without magnetic nulls. All results below are pathwise residual estimates on smooth solutions satisfying explicit patch hypotheses, not proofs of global existence, long-time shadowing, or dynamical derivation of the Hölder and critical-balance bounds.

---

## 1. Exact filtered Elsässer equations in a moving orthonormal frame

Fix a smooth, nonnegative, radial, compactly supported, unit-mass Eulerian convolution kernel $G_r(y) = r^{-3} G_1(y/r)$ with $\operatorname{supp}(G_1) \subset B(0, C_G)$, $\int_{\mathbb{R}^3} G_1(u)\,du = 1$, and constants
$$C_m \equiv \int_{\mathbb{R}^3} |\nabla^m G_1(u)|\,du \qquad (m = 1, 2).$$
(For a Gaussian kernel, $C_1 = 2\sqrt{2/\pi} \approx 1.595769$ in 3D, with super-exponential far-field tail decay replacing compact support.) For any filter width $r > 0$, write $\overline{g}_r = G_r * g$ and set
$$Z^\pm_r = \overline{z^\pm}_r = U_r \pm B_r, \qquad w^\pm_r = z^\pm - Z^\pm_r, \qquad \pi_r = p_{\mathrm{tot}} - \overline{p_{\mathrm{tot}}}_r, \qquad D_r = \partial_t + U_r \cdot \nabla.$$
Because $G_r$ commutes with $\partial_t$, $\nabla$, and $\Delta_x$, subtracting the filtered Elsässer equation from the exact one yields
$$(D_r \mp B_r \cdot \nabla + w^\mp_r \cdot \nabla) w^\pm_r = -\nabla \pi_r - w^\mp_r \cdot \nabla Z^\pm_r + \nabla \cdot \tau^\pm_r + f^\pm_{r} + \nu \Delta_x w^\pm_r, \tag{1}$$
where $f^\pm_r = f^\pm - \overline{f^\pm}_r$ and the subfilter Elsässer stress is
$$\tau^\pm_{r,ij} = \overline{z^\pm_i z^\mp_j}_r - Z^\pm_{r,i} Z^\mp_{r,j}, \qquad (\nabla \cdot \tau^\pm_r)_i = \partial_j \tau^\pm_{r,ij}.$$
Note that $\tau^\pm_r$ enters (1) with a plus sign because the resolved equation contains $-\nabla \cdot \tau^\pm_r$, and it does not vanish merely because filtering commutes with differentiation. Moreover $\tau^-_{r,kj} = \tau^+_{r,jk}$ identically.

### Exact centered convolution bounds

Let the local patch increment bound on scale $r$ be
$$d_r \equiv \sup_{x \in \mathcal{P},\; |y| \le C_G r} \max_{\pm} |z^\pm(x - y) - z^\pm(x)|.$$
Because $\int G_r(y)\,dy = 1$ and $\int \nabla G_r(y)\,dy = 0$:
1. **High-pass amplitude:**
   $$|w^\pm_r(x)| = \left|\int G_r(y)\bigl[z^\pm(x) - z^\pm(x-y)\bigr]\,dy\right| \le d_r. \tag{2a}$$
2. **Resolved gradient:**
   $$|\nabla Z^\pm_r(x)| = \left|\int \nabla G_r(y)\bigl[z^\pm(x-y) - z^\pm(x)\bigr]\,dy\right| \le C_1 \frac{d_r}{r}. \tag{2b}$$
3. **Subfilter stress divergence:** Writing the exact centered form
   $$\tau^\pm_{r,ij}(x) = \int G_r(y)\bigl[z^\pm_i(x-y) - Z^\pm_{r,i}(x)\bigr]\bigl[z^\mp_j(x-y) - Z^\mp_{r,j}(x)\bigr]\,dy,$$
   differentiating in $x_j$ kills both extra derivative terms identically because $\int G_r(y)[z^\pm(x-y) - Z^\pm_r(x)]\,dy = 0$. Since $|z^\pm(x-y) - Z^\pm_r(x)| \le |z^\pm(x-y) - z^\pm(x)| + |w^\pm_r(x)| \le 2 d_r$, we obtain
   $$\|\nabla \cdot \tau^\pm_r\|_\infty \le 4 C_1 \frac{d_r^2}{r}. \tag{2c}$$
4. **Second divergence of the subfilter stress:** Differentiating once more in $x_i$ and using $\partial_i Z^\pm_{r,i} = \nabla \cdot Z^\pm_r = 0$ and $\int (\partial_j G_r)(y)[z^\pm_i(x-y) - Z^\pm_{r,i}(x)]\,dy = \partial_j Z^\pm_{r,i}(x)$ yields
   $$\partial_i \partial_j \tau^\pm_{r,ij}(x) = \int (\partial_i \partial_j G_r)(y)\bigl[z^\pm_i(x-y) - Z^\pm_{r,i}(x)\bigr]\bigl[z^\mp_j(x-y) - Z^\mp_{r,j}(x)\bigr]\,dy - (\partial_i Z^-_{r,j})(\partial_j Z^+_{r,i}),$$
   so
   $$\|\partial_i \partial_j \tau^\pm_{r,ij}\|_\infty \le (4 C_2 + C_1^2) \frac{d_r^2}{r^2}. \tag{2d}$$
5. **Filtered induction equation:** Taking half the difference of the $+$ and $-$ filtered equations gives
   $$D_r B_r = B_r \cdot \nabla U_r - \frac{1}{2}\nabla \cdot (\tau^+_r - \tau^-_r) + \overline{f^b}_r + \nu \Delta_x B_r, \tag{2e}$$
   where $f^b = \frac{1}{2}(f^+ - f^-)$. Thus $\|D_r B_r\| \le |B_r|\|\nabla U_r\| + 4 C_1 d_r^2/r + \|\overline{f^b}_r\| + \nu\|\Delta_x B_r\|$.

### Moving orthonormal frame and non-integrability identities

On a directional cap where $|B_r| \asymp V > 0$, pick a fixed reference unit vector transverse to the cap, project it orthogonal to $e_3 = B_r / |B_r|$ and normalize to obtain $e_1$, and set $e_2 = e_3 \times e_1$. Then $E_r = [e_1, e_2, e_3] \in SO(3)$ satisfies
$$\|\nabla E_r\| \le C_E \frac{\|\nabla B_r\|}{V}, \qquad \|D_r E_r\| \le C_E \frac{\|D_r B_r\|}{V}.$$
Set $v^\pm_r = E_r^T w^\pm_r$, $\partial_i = e_i \cdot \nabla$, $\Omega_{i,r} = E_r^T \partial_i E_r$, and $\Omega_{D_r} = E_r^T D_r E_r$ (all skew-symmetric, $(\Omega_{i,r})_{ab} = e_a \cdot \partial_i e_b$). Writing $F^\pm_r = \nabla \cdot \tau^\pm_r + f^\pm_r + \nu \Delta_x w^\pm_r$, the exact component form of (1) is
$$(D_r \mp |B_r|\partial_3 + v^\mp_{r,i}\partial_i) v^\pm_r = -(\partial_i \pi_r)_{i=1}^3 - E_r^T(w^\mp_r \cdot \nabla Z^\pm_r) + E_r^T F^\pm_r - (\Omega_{D_r} \mp |B_r|\Omega_{3,r} + v^\mp_{r,i}\Omega_{i,r}) v^\pm_r. \tag{3}$$
The frame obeys three exact geometric identities (no integrability or commuting coordinates assumed):
- **Incompressibility:** Since $\sum_i (\Omega_{i,r})_{ia} = \sum_i e_i \cdot \partial_i e_a = \nabla \cdot e_a$,
  $$0 = \nabla \cdot w^\pm_r = \sum_{a=1}^3 \bigl[\partial_a v^\pm_{r,a} + (\nabla \cdot e_a) v^\pm_{r,a}\bigr]. \tag{4a}$$
- **Non-integrability and twist:** For all $a, b \in \{1,2,3\}$,
  $$[\partial_a, \partial_b] = \sum_{c=1}^3 \bigl[(\Omega_{a,r})_{cb} - (\Omega_{b,r})_{ca}\bigr]\partial_c, \qquad e_3 \cdot (\partial_1 e_2 - \partial_2 e_1) = -e_3 \cdot (\nabla \times e_3). \tag{4b}$$
- **Laplacian–parallel commutator:** For any smooth scalar $\pi$,
  $$[\Delta_x, \partial_3]\pi = (\Delta_x e_3)\cdot \nabla \pi + 2 \sum_{j=1}^3 (\partial_j e_3)\cdot \nabla(\partial_j \pi). \tag{4c}$$

---

## 2. Three-band decomposition and the intermediate inertial band ($\ell \ll \Delta$)

Suppose a target probe scale $\ell$ lies far below the outer guide-field scale $\Delta$ ($\ell \ll \Delta \ll L$), with target-scale amplitude $u_* = \epsilon V$ ($\epsilon \to 0$) and Hölder increment scaling across the inertial band:
$$d_r \le C_d u_* \left(\frac{r}{\ell}\right)^h \qquad (\ell \le r \le \Delta,\; 0 < h < 1). \tag{5}$$
In strong turbulence ($h > 0$, e.g. $h = 1/3$ for Goldreich–Sridhar 1995 or $h = 1/4$ for dynamic alignment), $d_\Delta \sim u_* (\Delta/\ell)^h \gg u_*$, so the single-filter hypothesis $|w^\pm_\Delta| \lesssim u_*$ fails whenever $\Delta \gg \ell$.

### 2.1 Exact three-band split and the coarse $\Delta$-frame obstruction

Introduce an intermediate guide-field scale $\mu$ with $\ell \le \mu \le \Delta$ and define the exact three-band decomposition
$$z^\pm = Z^\pm_\Delta + w^\pm_{\mathrm{int}} + w^\pm_\mu, \qquad w^\pm_{\mathrm{int}} = (G_\mu - G_\Delta)*z^\pm = Z^\pm_\mu - Z^\pm_\Delta = u_{\mathrm{int}} \pm b_{\mathrm{int}}, \qquad w^\pm_\mu = z^\pm - G_\mu * z^\pm,$$
so that $Z^\pm_\mu = Z^\pm_\Delta + w^\pm_{\mathrm{int}} = U_\mu \pm B_\mu$ and $w^\pm_\Delta = w^\pm_{\mathrm{int}} + w^\pm_\mu$. Substituting $D_\mu \mp B_\mu \cdot \nabla = D_\Delta \mp B_\Delta \cdot \nabla + w^\mp_{\mathrm{int}} \cdot \nabla$ into (1) at width $r = \mu$ displays every intermediate-band coupling explicitly in the coarse $\Delta$-frame:
$$(D_\Delta \mp B_\Delta \cdot \nabla + \underbrace{u_{\mathrm{int}}\cdot\nabla}_{\text{sweeping}} \underbrace{\mp\, b_{\mathrm{int}}\cdot\nabla}_{\text{field-line tilting}} + w^\mp_\mu \cdot \nabla) w^\pm_\mu = -\nabla \pi_\mu - w^\mp_\mu \cdot \nabla Z^\pm_\Delta \underbrace{- w^\mp_\mu \cdot \nabla w^\pm_{\mathrm{int}}}_{\text{intermediate shear}} + \nabla \cdot \tau^\pm_\mu + f^\pm_\mu + \nu \Delta_x w^\pm_\mu. \tag{6}$$

Comparing the intermediate-band terms against the target nonlinear scale $u_*^2/\ell$ when $d_\Delta \gg u_*$ reveals a sharp dichotomy:
- **Coarse velocity sweeping** $u_{\mathrm{int},\perp}\cdot\nabla_\perp w^\pm_\mu$ has raw magnitude $\sim (d_\Delta/u_*)(u_*^2/\ell) \sim (\Delta/\ell)^h (u_*^2/\ell) \gg u_*^2/\ell$. Because its patch-center value $u_{\mathrm{int}}(x_0, t)$ is spatially constant, a local Galilean boost absorbs $u_{\mathrm{int}}(x_0, t)\cdot\nabla$ identically into $D_\mu$. By (2b), the residual sweeping velocity $\delta u_{\mathrm{int}} = u_{\mathrm{int}}(x) - u_{\mathrm{int}}(x_0)$ satisfies
  $$\frac{|\delta_\perp u_{\mathrm{int}}\cdot\nabla_\perp w^\pm_\mu|}{u_*^2/\ell} \le C \frac{\ell d_\mu}{\mu u_*} \sim C\left(\frac{\ell}{\mu}\right)^{1-h}$$
  across perpendicular width $\ell$ (since $\|\nabla w_{\mathrm{int}}\| \le C_1(d_\mu/\mu + d_\Delta/\Delta)$ is dominated by the smaller scale $\mu$ for $h < 1$), and
  $$\frac{|\delta_\parallel u_{\mathrm{int}}\cdot\nabla_\perp w^\pm_\mu|}{u_*^2/\ell} \le C \frac{\ell_\parallel(\ell)\, d_\mu^2}{\mu V u_*} \sim C\left(\frac{\ell}{\mu}\right)^{1-2h}$$
  across parallel length $\ell_\parallel(\ell) = \ell/\epsilon$ **provided** the intermediate band satisfies critical-balance anisotropy $\|\partial_\parallel u_{\mathrm{int}}\| \sim d_\mu/\ell_\parallel(\mu) \sim d_\mu^2/(\mu V)$ (without anisotropy, the parallel residual is larger by $\epsilon^{-1}(\mu/\ell)^h$).
- **Coarse magnetic field-line tilting** $\mp b_{\mathrm{int},\perp}\cdot\nabla_\perp w^\pm_\mu$ likewise has magnitude $\sim (d_\Delta/u_*)(u_*^2/\ell) \sim (\Delta/\ell)^h (u_*^2/\ell) \gg u_*^2/\ell$, and **cannot be eliminated by any Galilean velocity boost**. It measures the exact angle misalignment $\delta\theta_{\Delta,\mu} = |b_{\mathrm{int},\perp}|/V \sim \epsilon(\Delta/\ell)^h \gg \epsilon$ between the coarse axis $e_{3,\Delta}$ and the $\mu$-aligned axis $e_{3,\mu}$, giving $\mp |B_\Delta|(\partial_{3,\mu} - \partial_{3,\Delta})w^\pm_\mu$ up to $O(\epsilon_\mu)$. Rotating the local guide-field frame from $E_\Delta$ to $E_\mu$ absorbs it identically.
- **Intermediate shear** $-w^\mp_\mu\cdot\nabla w^\pm_{\mathrm{int}}$ scales relative to $u_*^2/\ell$ as $O((\ell/\mu)^{1-h})$ for a target-scale eddy ($w_\ell \sim u_*$), and as $O(\gamma_\mu)$ with $\gamma_\mu \equiv \ell d_\mu^2/(\mu u_*^2) \sim (\ell/\mu)^{1-2h}$ for the full field $|w^\pm_\mu| \le d_\mu$. At order-one separation $\mu \asymp \ell$, this term is $O(1)$ (standard local-in-scale cascade).

Thus, in the coarse $\Delta$-frame with $d_\Delta \gg u_*$, the reduced equation **cannot** drop $w^\mp_{\mathrm{int}}\cdot\nabla w^\pm_\mu$; both sweeping and tilting dominate by $(\Delta/\ell)^h$.

### 2.2 Theorem 1 ($\mu$-frame closure retaining the sub-band $(\ell, \mu]$)

Absorb $w^\pm_{\mathrm{int}}$ into $Z^\pm_\mu = Z^\pm_\Delta + w^\pm_{\mathrm{int}}$ and work in the moving $\mu$-aligned frame $(D_\mu, E_\mu)$, keeping the **entire** high-pass field $w^\pm_\mu = z^\pm - Z^\pm_\mu$ (including the sub-band $(\ell, \mu]$ of amplitude $d_\mu \gg u_*$ — **no** hypothesis $d_\mu \lesssim u_*$ is imposed!). Assume on a patch $\mathcal{P}$ of perpendicular width $\sim \ell$ and parallel length $\sim \ell_\parallel(\ell) = \ell/\epsilon$:
1. Increment bound (5) with **$0 < h < 1/2$**, and local Alfvénic smallness $\epsilon_\mu \equiv d_\mu / V = \epsilon (d_\mu/u_*) \ll 1$.
2. Target-scale perpendicular gradient $\|\nabla_\perp w^\pm_\mu\| \le C u_*/\ell$ (for an active sub-$\ell$ range $[\eta, \ell)$ without a UV floor at $\ell$, see Corollary 2 below) and local critical-balance parallel gradient $\|\partial_{3,\mu} v^\pm_\mu\| \le C \epsilon_\mu u_*/\ell$ (which includes the $\epsilon_\mu$-tilting projection of $\nabla_\perp w_\ell$ along $e_{3,\mu}$).
3. Negligible resolved forcing/diffusion rate: $\epsilon_\mu \frac{\ell}{u_*^2}(\|\overline{f^b}_\mu\| + \nu\|\Delta_x B_\mu\|) + \frac{\ell}{u_*^2}(\|f^\pm_\mu\| + \nu\|\Delta_x w^\pm_\mu\|) = o(1)$.

Define the dimensionless $\mu$-frame strain/stress/rotation parameter
$$\gamma_\mu \equiv \frac{\ell d_\mu^2}{\mu u_*^2} \le C_d^2 \left(\frac{\ell}{\mu}\right)^{1-2h}. \tag{7}$$
Then every non-RMHD term in (3) at filter width $r = \mu$, normalized by $u_*^2/\ell$, satisfies:
- **Coarse strain** $E_\mu^T(w^\mp_\mu \cdot \nabla Z^\pm_\mu)$: $\le C_1 d_\mu^2/\mu = C_1 \gamma_\mu (u_*^2/\ell)$.
- **Sub-$\mu$ stress** $E_\mu^T(\nabla \cdot \tau^\pm_\mu)$: $\le 4 C_1 d_\mu^2/\mu = 4 C_1 \gamma_\mu (u_*^2/\ell)$.
- **Frame time rotation** $\Omega_{D_\mu} v^\pm_\mu$: by (2e) and $|B_\mu|/V = O(1)$, $\le C_E(C_1 + 4 C_1 \epsilon_\mu) d_\mu^2/\mu + C_E \epsilon_\mu(\|\overline{f^b}_\mu\| + \nu\|\Delta_x B_\mu\|) = O(\gamma_\mu u_*^2/\ell)$ (plus resolved forcing/diffusion).
- **Guide-field curvature** $|B_\mu|\Omega_{3,\mu} v^\pm_\mu$: $\le C_E |B_\mu|(\|\partial_{3,\mu} B_\mu\|/V) d_\mu \le C_E C_1 d_\mu^2/\mu = C_E C_1 \gamma_\mu (u_*^2/\ell)$.
- **Nonlinear frame rotation** $(v^\mp_{\mu,i}\Omega_{i,\mu}) v^\pm_\mu$: $\le C_E C_1 (d_\mu^2/V)(d_\mu/\mu) = C_E C_1 \epsilon_\mu \gamma_\mu (u_*^2/\ell)$.
- **Longitudinal nonlinear transport** $v^\mp_{\mu,3}\partial_{3,\mu} v^\pm_{\mu,\perp}$: $\le C d_\mu (\epsilon_\mu u_*/\ell) = C \epsilon(d_\mu/u_*)^2 (u_*^2/\ell)$.
- **Spatial variation of $|B_\mu|$** across $(\ell, \ell_\parallel(\ell))$: $|B_\mu(x) - |B_\mu(x_0)|| \le C_1 (d_\mu/\mu)\ell + C_1(d_\mu^2/(\mu V))\ell_\parallel(\ell) = O([(\ell/\mu)^{1-h} + (\ell/\mu)^{1-2h}] u_*)$, so replacing $|B_\mu|$ by a patch constant costs $O(\gamma_\mu u_*^2/\ell)$ (plus $\epsilon_\mu$ tilting factor bounded by $\epsilon(d_\mu/u_*)^2\cdot(\ell/\mu)^{1-2h} \ll \gamma_\mu$).
- **Exact divergence error** from (4a): since $|\nabla \cdot e_a| \le C_E C_1 d_\mu/(\mu V) = C_E C_1 \epsilon \gamma_\mu u_*/(d_\mu \ell)$ (equivalently $C_E C_1 \epsilon_\mu/\mu$),
  $$\nabla_\perp^{\mathrm{loc}} \cdot v^\pm_{\mu,\perp} = -\sigma^\pm_\mu = O\!\left((\epsilon_\mu + \epsilon \gamma_\mu)\frac{u_*}{\ell}\right), \qquad \sigma^\pm_\mu \equiv \partial_{3,\mu} v^\pm_{\mu,3} + \sum_{a=1}^3 (\nabla\cdot e_a) v^\pm_{\mu,a}. \tag{8}$$

Therefore the transverse components obey (before pressure closure, completed in Section 3):
$$(D_\mu \mp |B_\mu|\partial_{3,\mu} + v^\mp_{\mu,\perp}\cdot\nabla_\perp^{\mathrm{loc}}) v^\pm_{\mu,\perp} = -\nabla_\perp^{\mathrm{loc}}\pi_\mu + O\!\left(\Bigl[\epsilon\left(\frac{d_\mu}{u_*}\right)^2 + \gamma_\mu\Bigr]\frac{u_*^2}{\ell}\right). \tag{9}$$
In (9), the perpendicular sweeping $v^\mp_{(\ell,\mu],\perp}\cdot\nabla_\perp^{\mathrm{loc}} v^\pm_{\ell,\perp}$ and magnetic tilting $\mp b_{(\ell,\mu],\perp}\cdot\nabla_\perp^{\mathrm{loc}} v^\pm_{\ell,\perp}$ of the sub-band $(\ell, \mu]$ (each of raw size $(d_\mu/u_*)(u_*^2/\ell)$) are **faithfully retained** inside the closed RMHD operator $\mp|B_\mu|\partial_{3,\mu} + v^\mp_{\mu,\perp}\cdot\nabla_\perp^{\mathrm{loc}}$, where they combine into the true $\ell$-scale Alfvén wave propagation $\mp|B_\ell|\partial_{3,\ell} v^\pm_{\ell,\perp}$ plus perpendicular eddy advection.

### 2.3 Explicit closure window and sharp breakdown at $h = 1/2$

Setting $\mu/\ell = \epsilon^{-\alpha}$ and using (5), all error ratios scale as powers of $\epsilon$:
$$\epsilon\left(\frac{d_\mu}{u_*}\right)^2 \lesssim \epsilon^{1 - 2h\alpha}, \qquad \gamma_\mu \lesssim \epsilon^{(1-2h)\alpha}, \qquad \epsilon_\mu \lesssim \epsilon^{1-h\alpha}, \qquad \frac{\ell_\parallel(\ell)}{\mu} = \epsilon^{\alpha - 1}.$$
- **Full closure window ($0 < h < 1/2$):** Both $\epsilon(d_\mu/u_*)^2 \to 0$ and $\gamma_\mu \to 0$ hold for every $\mu$ in
  $$1 \ll \frac{\mu}{\ell} \ll \epsilon^{-1/(2h)}, \tag{10}$$
  and the stricter frame-variation condition $\ell_\parallel(\ell)/\mu \ll 1$ (used in Section 3 for patch localization of the pressure Poisson comparison) holds across the non-empty open interval $1 < \alpha < \frac{1}{2h}$ (non-empty precisely because $0 < h < 1/2$). Balancing $\epsilon^{1-2h\alpha} = \epsilon^{\alpha-1}$ gives the optimal exponent
  $$\alpha_* = \frac{2}{1 + 2h}, \qquad \epsilon(d_{\mu_*}/u_*)^2 \asymp \frac{\ell_\parallel(\ell)}{\mu_*} \asymp \epsilon^{\frac{1-2h}{1+2h}} \to 0, \qquad \gamma_{\mu_*} \asymp \epsilon^{\frac{2(1-2h)}{1+2h}} \to 0,$$
  with $\mu_*/L \asymp \epsilon^{\frac{1}{h} - \frac{2}{1+2h}} = \epsilon^{\frac{1}{h(1+2h)}} \to 0$ (deep inside the inertial range). Specifically:
  - Goldreich–Sridhar ($h = 1/3$): $\alpha_* = 6/5$, $\epsilon(d_{\mu_*}/u_*)^2 = \ell_\parallel/\mu_* = \epsilon^{1/5}$, $\gamma_{\mu_*} = \epsilon^{2/5}$, $\epsilon_{\mu_*} = \epsilon^{3/5}$, $\mu_*/L = \epsilon^{9/5}$.
  - Dynamic alignment ($h = 1/4$): $\alpha_* = 4/3$, $\epsilon(d_{\mu_*}/u_*)^2 = \ell_\parallel/\mu_* = \epsilon^{1/3}$, $\gamma_{\mu_*} = \epsilon^{2/3}$, $\epsilon_{\mu_*} = \epsilon^{2/3}$, $\mu_*/L = \epsilon^{8/3}$.
- **Sharp breakdown ($h \ge 1/2$):** At $h = 1/2$ (corresponding to an energy spectrum $E(k) \propto k^{-2}$), $\gamma_\mu = \ell d_\mu^2/(\mu u_*^2) \sim (\mu/\ell)^0 = O(1)$ for all $\mu \ge \ell$. For $h > 1/2$, $\gamma_\mu \sim (\mu/\ell)^{2h-1} \to \infty$ as $\mu/\ell \to \infty$. Thus the coarse-field strain and subfilter stress bounds cease to decay at $h = 1/2$.
- **Special case $d_\Delta \lesssim u_*$:** When $\mu = \Delta$ and $d_\Delta \lesssim u_*$, (9) reduces directly to the single-filter estimate with error $O((\epsilon + \gamma) u_*^2/\ell)$ and divergence $O((\epsilon + \epsilon\gamma) u_*/\ell)$.

### 2.4 Corollary 2 (active sub-$\ell$ range: bandpass field $\widetilde{w}^\pm_\ell$)

If an active inertial sub-range $[\eta, \ell)$ exists below the probe scale ($\eta \ll \ell \ll \mu \le \Delta$), apply the low-pass filter $G_{\ell_-}$ ($\ell_- \asymp \ell$) to (1) at width $r = \mu$ and set $\widetilde{w}^\pm_\ell = G_{\ell_-} * w^\pm_\mu$, $\widetilde{\pi}_\ell = G_{\ell_-} * \pi_\mu$. Then:
1. $\|\widetilde{w}^\pm_\ell\|_\infty \le d_\mu$ (sub-band $(\ell, \mu]$ still included), and $\|\nabla_\perp \widetilde{w}^\pm_\ell\|_\infty = \|(\nabla_\perp G_{\ell_-}) * w^\pm_\mu\|_\infty \le C d_{\ell_-}/\ell_- \asymp C u_*/\ell$ holds **automatically from (5)** with no ultraviolet cutoff hypothesis.
2. For any divergence-free $A$ and bandpass/convolution kernel $K$, integration by parts gives the exact Constantin–E–Titi commutator identity
   $$K * (A \cdot \nabla z) - A \cdot \nabla (K * z) = \int (\partial_{y_j} K(y))\,\bigl[A_j(x-y) - A_j(x)\bigr]\bigl[z(x-y) - z(x)\bigr]\,dy. \tag{11}$$
   Applying (11) with $K = G_{\ell_-}$, $A = Z^\mp_\mu$, $z = w^\pm_\mu$, and using $|Z^\mp_\mu(x-y) - Z^\mp_\mu(x)| \le C_1 C_G \ell_- d_\mu/\mu$ and $|w^\pm_\mu(x-y) - w^\pm_\mu(x)| \le d_{\ell_-} + C_1 C_G \ell_- d_\mu/\mu \le C d_{\ell_-}$ gives
   $$\bigl\|[G_{\ell_-}, Z^\mp_\mu \cdot \nabla] w^\pm_\mu\bigr\|_\infty \le C \frac{d_\mu d_{\ell_-}}{\mu} \le C \left(\frac{\ell}{\mu}\right)^{1-h} \frac{u_*^2}{\ell},$$
   which vanishes strictly faster than $\gamma_\mu \sim (\ell/\mu)^{1-2h}$.
3. The exact sub-$\ell_-$ stress of the high-pass field, $\widetilde{\tau}^{\pm,\mathrm{hi}}_{\ell_-,ij} = G_{\ell_-}*(w^\pm_{\mu,i} w^\mp_{\mu,j}) - \widetilde{w}^\pm_{\ell,i} \widetilde{w}^\mp_{\ell,j}$, enters the RHS as $-\nabla\cdot\widetilde{\tau}^{\pm,\mathrm{hi}}_{\ell_-}$ and represents the active scale-$\ell$ turbulent energy cascade flux; all sub-$\mu$ strain, stress, and frame-rotation terms remain $O(\gamma_\mu u_*^2/\ell)$.

---

## 3. Closed perpendicular RMHD pressure and parallel pressure estimate

Fix the guide-field scale $\mu$ (with $\Delta$ as the special case $\mu = \Delta$) and suppress the subscript $\mu$ on $E, e_a, \Omega_a, Z^\pm, w^\pm, v^\pm, \pi, \tau^\pm$ where unambiguous.

### 3.1 Exact 3D high-pass Poisson equation and compact kernel support

Applying $I - G_\mu$ to $-\Delta_x p_{\mathrm{tot}} = \partial_j \partial_k (z^+_j z^-_k)$ and substituting $z^\pm = Z^\pm + w^\pm$ gives the exact high-pass Poisson equation (symmetric in $+$ and $-$):
$$-\Delta_x \pi = S_{ww} + S_{\mathrm{cross}} - S_{\mathrm{sub}}, \tag{12}$$
where
$$S_{ww} = (\partial_j w^-_k)(\partial_k w^+_j), \qquad S_{\mathrm{cross}} = \nabla \cdot (w^+ \cdot \nabla Z^- + w^- \cdot \nabla Z^+), \qquad S_{\mathrm{sub}} = \nabla \cdot (\nabla \cdot \tau^+).$$
Let $\Phi(x) = (4\pi|x|)^{-1}$ be the 3D Newtonian potential and $K^{\mathrm{hi}}_\mu = \Phi - G_\mu * \Phi$ the high-pass Green's function.

**Lemma 1 (Compact support of the high-pass Poisson kernel).** If $G_\mu$ is radial, unit-mass, and supported in $B(0, C_G \mu)$, then $K^{\mathrm{hi}}_\mu(x) \equiv 0$ identically for all $|x| > C_G \mu$.
*Proof.* For $|x| > C_G \mu$, $y \mapsto \Phi(x - y)$ is harmonic on $B(0, C_G \mu)$; by the spherical mean-value theorem (Newton's shell theorem), $\int G_\mu(y)\Phi(x-y)\,dy = \Phi(x) \int G_\mu(y)\,dy = \Phi(x)$. $\square$

**Lemma 2 (Pointwise far-field pressure gradient bound).** Fix a patch $\mathcal{P}$ centered at $x_0$ and a cutoff radius $R_\perp$ satisfying $\ell \ll R_\perp \le C_G \mu$. Split $S = \chi S + (1-\chi) S$ with a smooth cutoff $\chi$ equal to $1$ on $\mathcal{C} = \{|x'_\perp - x_{0,\perp}| \le R_\perp,\, |x'_3 - x_{0,3}| \le R_\parallel\}$ ($R_\parallel \ge R_\perp$) and $0$ outside $2\mathcal{C}$. Then for $0 < h < 1/2$, the far-field high-pass pressure $\pi_{\mathrm{far}} = K^{\mathrm{hi}}_\mu * [(1-\chi) S]$ obeys
$$\|\nabla_x \pi_{\mathrm{far}}\|_{L^\infty(\mathcal{P})} \le \frac{C}{1 - 2h}\left(\frac{\ell}{R_\perp}\right)^{1-2h}\frac{u_*^2}{\ell}. \tag{13}$$
*Proof.* By incompressibility, $S(x') = \partial'_j \partial'_k \bigl[(z^+_j(x') - z^+_j(x))(z^-_k(x') - z^-_k(x))\bigr]$ identically for any fixed $x \in \mathcal{P}$. Writing $\partial_{x_m}\pi_{\mathrm{far}}(x) = \int \partial_{y_m} K^{\mathrm{hi}}_\mu(y)\,(1 - \chi(x-y))\,S(x-y)\,dy$, Lemma 1 restricts the integral to $|y| \le C_G \mu$, while $1 - \chi(x-y)$ vanishes on $|y_\perp| \le R_\perp/2, |y_3| \le R_\parallel/2$. Integrating by parts twice in $y$ yields zero boundary terms and moves $\partial_{y_j}\partial_{y_k}$ onto $(1-\chi)\partial_{y_m}K^{\mathrm{hi}}_\mu$. Since $|\nabla^n K^{\mathrm{hi}}_\mu(y)| \le C |y|^{-1-n}$ for all $0 < |y| \le C_G \mu$ and $|\nabla^s(1-\chi)| \le C |y|^{-s}$ on the transition zone, the resulting kernel is bounded by $C |y|^{-4}$. Using (5),
$$|\nabla_x \pi_{\mathrm{far}}(x)| \le C \int_{R_\perp/2}^{C_G \mu} r^{-4} d_r^2 \cdot r^2\,dr \le C \frac{u_*^2}{\ell^{2h}} \int_{R_\perp/2}^{C_G \mu} r^{2h-2}\,dr \le \frac{C}{1-2h}\left(\frac{\ell}{R_\perp}\right)^{1-2h}\frac{u_*^2}{\ell}.$$
(At $h = 1/2$ the integral diverges logarithmically as $\ln(2 C_G \mu/R_\perp)$; for $h > 1/2$ it grows as $(\mu/\ell)^{2h-1}$.) $\square$

### 3.2 Moving-frame Poisson decomposition and the closed 2D RMHD pressure

Because $E \in SO(3)$, the Frobenius contraction $S_{ww} = (\partial_j w^-_k)(\partial_k w^+_j)$ is rotation-invariant:
$$S_{ww} = \sum_{a,b=1}^3 \bigl(\partial_a v^-_b + (\Omega_a v^-)_b\bigr)\bigl(\partial_b v^+_a + (\Omega_b v^+)_a\bigr) = S_\perp^{\mathrm{RMHD}} + S_{\mathrm{long}} + S_\Omega, \tag{14}$$
where
$$S_\perp^{\mathrm{RMHD}} = \sum_{\alpha,\beta=1}^2 (\partial_\alpha v^-_\beta)(\partial_\beta v^+_\alpha)$$
is the closed transverse RMHD Poisson source, $S_{\mathrm{long}}$ collects all terms with at least one index equal to $3$, and $S_\Omega$ collects all terms containing $\Omega_a$. Define the closed perpendicular RMHD pressure $P_\perp^{\mathrm{RMHD}}$ by
$$-\Delta_\perp^{\mathrm{loc}} P_\perp^{\mathrm{RMHD}} = S_\perp^{\mathrm{RMHD}}, \qquad \Delta_\perp^{\mathrm{loc}} \equiv \partial_1^2 + \partial_2^2. \tag{15}$$
By the exact non-integrability identity (4b), $S_\perp^{\mathrm{RMHD}}$ is related to the direct 2D divergence of the retained transverse nonlinearity by
$$\nabla_\perp^{\mathrm{loc}}\cdot(v^\mp_\perp\cdot\nabla_\perp^{\mathrm{loc}} v^\pm_\perp) - S_\perp^{\mathrm{RMHD}} = v^\mp_\perp\cdot\nabla_\perp^{\mathrm{loc}}(-\sigma^\pm) + \sum_{\alpha,\beta=1}^2 v^\mp_\beta [\partial_\alpha, \partial_\beta] v^\pm_\alpha, \tag{16}$$
where $\sigma^\pm = \partial_3 v^\pm_3 + \sum_a (\nabla\cdot e_a) v^\pm_a = O((\epsilon_\mu + \epsilon\gamma_\mu) u_*/\ell)$ by (8), and the commutator term contains the guide-field twist $e_3\cdot(\partial_1 e_2 - \partial_2 e_1) = -e_3\cdot(\nabla\times e_3)$. Both terms on the right of (16) are strictly subdominant ($O((\epsilon(d_\mu/u_*)^2 + \epsilon_\mu\gamma_\mu) u_*^2/\ell^2)$). Note that $S_\perp^{\mathrm{RMHD}}$ is sharper than $\frac{1}{2}\sum_\pm \nabla_\perp^{\mathrm{loc}}\cdot(v^\mp_\perp\cdot\nabla_\perp^{\mathrm{loc}} v^\pm_\perp)$ when $d_\mu \gg u_*$, because it avoids the extra factor $d_\mu/u_*$ from $v^\mp_{(\ell,\mu],\perp}\cdot\nabla_\perp\sigma^\pm$.

### 3.3 Theorem 2 (Exact Plancherel bounds, perpendicular closure, and parallel estimate)

In any orthonormal frame $E_0$ frozen at $x_0$ (with Cartesian coordinates $(y_1, y_2, y_3)$ and Fourier modes $(k_\perp, k_3)$, $k^2 = k_\perp^2 + k_3^2$), write $\pi_T = (-\Delta)^{-1}\partial_\alpha\partial_\beta T_{\alpha\beta}$ and $P_{\perp,T} = (-\Delta_\perp)^{-1}\partial_\alpha\partial_\beta T_{\alpha\beta}$ for any 2D tensor $T_{\alpha\beta}$ ($\alpha, \beta \in \{1,2\}$). By Cauchy–Schwarz ($|k_\alpha k_\beta \widehat{T}_{\alpha\beta}| \le k_\perp^2 |\widehat{T}|_F$) and AM–GM ($2|k_\perp||k_3| \le k_\perp^2 + k_3^2$), Plancherel's theorem yields four **unconditional, log-free $L^2$ bounds** on $\mathbb{R}^3$ or $\mathbb{T}^3$:
1. **3D-to-2D Poisson difference:**
   $$\left|\frac{k_\perp k_3^2}{k_\perp^2(k_\perp^2 + k_3^2)} k_\perp^2\right| = \frac{|k_\perp||k_3|}{k_\perp^2 + k_3^2}|k_3| \le \frac{1}{2}|k_3| \implies \bigl\|\nabla_\perp(\pi_T - P_{\perp,T})\bigr\|_{L^2} \le \frac{1}{2}\|\partial_3 T\|_{L^2}. \tag{17a}$$
2. **Parallel pressure gradient of the transverse source:**
   $$\left|\frac{k_3 k_\alpha k_\beta}{k_\perp^2 + k_3^2}\right| \le |k_3| \implies \bigl\|\partial_3 \pi_T\bigr\|_{L^2} \le \|\partial_3 T\|_{L^2}. \tag{17b}$$
3. **Subfilter-stress pressure gradient:** Setting $\pi_{\mathrm{sub}} = (-\Delta)^{-1}\nabla\cdot(\nabla\cdot\tau^+)$, $|k k_j/k^2| \le 1$ gives
   $$\bigl\|\nabla \pi_{\mathrm{sub}}\bigr\|_{L^2} \le \|\nabla\cdot\tau^+\|_{L^2}. \tag{17c}$$
4. **Resolved-fluctuation cross pressure gradient:** Setting $\pi_{\mathrm{cross}} = (-\Delta)^{-1} S_{\mathrm{cross}}$,
   $$\bigl\|\nabla \pi_{\mathrm{cross}}\bigr\|_{L^2} \le \|w^+\cdot\nabla Z^- + w^-\cdot\nabla Z^+\|_{L^2}. \tag{17d}$$
Similarly, writing $S_{\mathrm{long}}$ in divergence form $\partial_\alpha\partial_3(v^-_3 v^+_\alpha + v^-_\alpha v^+_3) + \partial_3^2(v^-_3 v^+_3)$ and using $|k k_\alpha/k^2| \le 1$, $|k k_3/k^2| \le 1$ gives
$$\bigl\|\nabla \pi_{\mathrm{long}}\bigr\|_{L^2} \le \|\partial_3(v^-_3 v^+_\perp + v^-_\perp v^+_3)\|_{L^2} + \|\partial_3(v^-_3 v^+_3)\|_{L^2}. \tag{17e}$$

**Localization to the evolving curved frame.** Consider an anisotropic patch $\mathcal{P}$ of perpendicular width $R_\perp$ and parallel length $R_\parallel$ satisfying $R_\perp = c\mu$ and $\ell_\parallel(\ell) \ll R_\parallel \ll \mu$ (realizable throughout $1 < \alpha < \frac{1}{2h}$ in (10)). Let $\widetilde{L}^2(\mathcal{P})$ denote the volume-normalized $L^2$ norm $|\mathcal{P}|^{-1/2}\|\cdot\|_{L^2(\mathcal{P})}$. On $2\mathcal{P}$:
- The frame angle variation obeys $\delta\theta = \sup_{2\mathcal{P}} |E_\mu(x) - E_0| \le C \|\nabla E_\mu\| R_\parallel \le C \epsilon_\mu (R_\parallel/\mu) \ll \epsilon_\mu$.
- Applying (17a)–(17e) to the localized field (using Lemma 2 for the exterior $(1-\chi)S$ and integrating by parts in the cutoff zone $2\mathcal{P}\setminus\mathcal{P}$ for both the 3D kernel $K^{\mathrm{hi}}_\mu$ and the 2D kernel $-\frac{1}{2\pi}\ln|y_\perp|$, each contributing $O((\ell/R_\perp)^{1-2h} u_*^2/\ell)$ since $\int_{-R_\parallel}^{R_\parallel}(R_\perp^2 + y_3^2)^{h-2}\,dy_3 \le C R_\perp^{2h-3}$ uniformly in $R_\parallel/R_\perp$) yields:
  - $\|\partial_3(v^-_\perp \otimes v^+_\perp)\|_{\widetilde{L}^2} \le C \epsilon_\mu d_\mu u_*/\ell = C \epsilon(d_\mu/u_*)^2 (u_*^2/\ell)$,
  - $\|\nabla \pi_{\mathrm{long}}\|_{\widetilde{L}^2} \le C \epsilon(d_\mu/u_*)^2 (u_*^2/\ell)$,
  - $\|\nabla \pi_{\mathrm{sub}}\|_{\widetilde{L}^2} \le C d_\mu^2/\mu = C \gamma_\mu (u_*^2/\ell)$,
  - $\|\nabla \pi_{\mathrm{cross}}\|_{\widetilde{L}^2} \le C d_\mu^2/\mu = C \gamma_\mu (u_*^2/\ell)$,
  - $\|\nabla \pi_\Omega\|_{\widetilde{L}^2} \le C \epsilon\gamma_\mu (u_*^2/\ell)$ (since $|\Omega_a v^\pm| \le C_E C_1 \epsilon\gamma_\mu u_*/\ell$),
  - Frame-comparison error between $E_\mu(x)$ and $E_0$: $O(\delta\theta\, d_\mu u_*/\ell) = O\bigl((R_\parallel/\mu)\,\epsilon(d_\mu/u_*)^2 u_*^2/\ell\bigr)$, and the non-commutator (4c) in $-\Delta_x(\partial_3\pi) = \partial_3 S + (\Delta_x e_3)\cdot\nabla\pi + 2\sum_j(\partial_j e_3)\cdot\nabla(\partial_j\pi)$ contributes $O(\epsilon_\mu (\ell/\mu) u_*^2/\ell)$ (exact geometric curvature coupling $\kappa \ell \cdot u_*^2/\ell$).

Combining these estimates gives **both** the closed perpendicular RMHD pressure reduction and the parallel pressure estimate:
$$\bigl\|\nabla_\perp^{\mathrm{loc}}(\pi_\mu - P_\perp^{\mathrm{RMHD}})\bigr\|_{\widetilde{L}^2(\mathcal{P})} \le C\!\left[\epsilon\left(\frac{d_\mu}{u_*}\right)^2 + \gamma_\mu + \left(\frac{\ell}{R_\perp}\right)^{1-2h}\right]\frac{u_*^2}{\ell}, \tag{18a}$$
$$\bigl\|\partial_{3,\mu}\pi_\mu\bigr\|_{\widetilde{L}^2(\mathcal{P})} \le C\!\left[\epsilon\left(\frac{d_\mu}{u_*}\right)^2 + \gamma_\mu + \left(\frac{\ell}{R_\perp}\right)^{1-2h}\right]\frac{u_*^2}{\ell}. \tag{18b}$$
With $R_\perp = c\mu$, $(\ell/R_\perp)^{1-2h} = O(\gamma_\mu)$. Substituting (18a) into (9) yields the **closed** perpendicular RMHD system
$$(D_\mu \mp |B_\mu|\partial_{3,\mu} + v^\mp_{\mu,\perp}\cdot\nabla_\perp^{\mathrm{loc}}) v^\pm_{\mu,\perp} = -\nabla_\perp^{\mathrm{loc}} P_\perp^{\mathrm{RMHD}} + O_{\widetilde{L}^2}\!\left(\Bigl[\epsilon\left(\frac{d_\mu}{u_*}\right)^2 + \gamma_\mu\Bigr]\frac{u_*^2}{\ell}\right), \qquad -\Delta_\perp^{\mathrm{loc}} P_\perp^{\mathrm{RMHD}} = \sum_{\alpha,\beta=1}^2 (\partial_\alpha v^-_{\mu,\beta})(\partial_\beta v^+_{\mu,\alpha}). \tag{19}$$
(In the special case $d_\Delta \lesssim u_*$ with $\mu = \Delta$, (18a)–(19) reduce identically to $O((\epsilon + \gamma) u_*^2/\ell)$.)

**Closed parallel-component equation.** Substituting (18b) and the same Theorem 1 bounds into the third component of (3) gives
$$(D_\mu \mp |B_\mu|\partial_{3,\mu} + v^\mp_{\mu,\perp}\cdot\nabla_\perp^{\mathrm{loc}}) v^\pm_{\mu,3} = O_{\widetilde{L}^2}\!\left(\Bigl[\epsilon\left(\frac{d_\mu}{u_*}\right)^2 + \gamma_\mu\Bigr]\frac{u_*^2}{\ell}\right). \tag{20}$$
This rigorously justifies the statement that at leading order the parallel components (slow/pseudo-Alfvén modes) are passively transported along the local guide field and advected by $v^\mp_{\mu,\perp}$. Note the necessity of anisotropy: if modes with $|k_3| \gtrsim |k_\perp|$ are present, then $|k_3|/(k_\perp^2 + k_3^2)^{1/2} = O(1)$, both the 3D-to-2D pressure mismatch (17a) and $|\partial_3\pi|/|\nabla_\perp P_\perp^{\mathrm{RMHD}}|$ become $O(1)$, and both (19) and (20) break down.

---

## 4. Frozen-axis test, random patches, and scope

- **Frozen-axis criterion:** Replacing the local axis $e_3(x, t)$ on a patch by a single frozen axis $e_3(x_0, t_0)$ with angle error $\delta\theta = \sup_{\mathcal{P}} |e_3(x, t) - e_3(x_0, t_0)|$ shifts the parallel derivative by $(\partial_{3,\mathrm{loc}} - \partial_{3,\mathrm{frz}})v^\pm = O(\delta\theta\, u_*/\ell)$ and the parallel pressure gradient by $(e_3(x) - e_3(x_0))\cdot\nabla_\perp\pi = O(\delta\theta\, u_*^2/\ell)$. Thus a frozen axis is valid only when $\delta\theta = o(\epsilon)$ (for $\ell$-scale critical balance; or $\delta\theta = o(\epsilon_\mu)$ in the $\mu$-frame). Field-line curvature radius comparable to $\ell_\parallel$ or rotation angle of order $1$ over one nonlinear time leaves $O(1)$ errors.
- **Random patches:** All estimates are pathwise; for random turbulent fields, (19)–(20) hold in probability whenever the patch hypotheses (increment bound (5) with $0 < h < 1/2$, Alfvénic smallness $\epsilon_\mu \ll 1$, and critical-balance anisotropy) hold with probability tending to $1$.
- **Scope:** This analysis establishes the exact residual equations, closure conditions, optimal guide-field cutoff window, pressure closures, and sharp obstructions ($d_\Delta \gg u_*$ in a $\Delta$-frame, $h \ge 1/2$, isotropic modes, and $\delta\theta \gtrsim \epsilon$ in frozen frames). It does not prove global regularity, long-time shadowing, or derive (5) and critical balance dynamically from the MHD PDEs.

## 5. Numerical verification summary

All exact identities, scaling hierarchies, Plancherel bounds, curved-frame vs. frozen-frame comparisons, and compact Green's kernel support properties are verified in `check.py` (deterministic seeded 3D spectral/FFT implementation, executed remotely with `python3 -W error check.py` and single-threaded BLAS; full output in `check_output.txt`, ending with `ALL CHECKS PASSED`). Key verified values:

- **Test 1 — Curved, twisted, evolving 3D guide field ($n = 32$, $\mathrm{rms}(e_3\cdot\nabla\times e_3) = 0.085331$):**
  orthogonality `max|E^T E - I| = 6.661e-16`; `max|div B| = 1.978e-14`, `max|div w+| = 1.424e-15`; `max|Omega + Omega^T| = 1.260e-14`; `max|Omega_D + Omega_D^T| = 5.302e-10` (central time difference $\delta t = 10^{-6}$); twist identity `1.596e-15`; moving-frame Elsässer identity `1.290e-10`; moving-frame divergence identity `2.240e-15`; non-integrable $[\partial_1,\partial_2]$ commutator `2.226e-14`; Poisson-source rotation invariance `8.327e-16`; $[\Delta_x,\partial_3]\pi$ commutator `3.225e-13`; 2D-divergence vs. bilinear-source identity (16) `5.378e-14`; 2D divergence-free Constantin–E–Titi commutator (11) `2.304e-15`.
- **Test 2 — Three-band decomposition & intermediate-band hierarchy:**
  exact split `max|w_D - (w_int + w_mu)| = 3.469e-18`; 3D Gaussian constant $C_1 = 2\sqrt{2/\pi} = 1.595769$; sub-$\mu$ stress bound ratio $\|\nabla\cdot\tau_\mu\|_\infty/(4 C_1 d_\mu^2/\mu) = 0.000808 \le 1$. Direct 3D check ($k_\ell = 12$, $k_{\mathrm{int}} = 2$, $d_{\mathrm{int}}/u_* = 1.817121$): both $|u_{\mathrm{int}}\cdot\nabla w_\ell|_\infty/(u_*^2/\ell)$ and $|b_{\mathrm{int}}\cdot\nabla w_\ell|_\infty/(u_*^2/\ell)$ equal `1.817121`; a patch-center Galilean boost reduces velocity sweeping to `0.243448`, while magnetic tilting remains `0.908560`. Sub-$\mu$ stress ratio $(\ell/\mu)^{1-2h}$ decays for $h = 0.2500$ (`0.125000` to `0.015625` from $\mu/\ell = 64$ to $4096$) and $h = 0.3333$ (`0.250000` to `0.062500`), is marginal at $h = 0.5000$ (`1.000000`), and grows for $h = 0.6667$ (`4.000000` to `16.000000`). Along $\mu/\ell = \epsilon^{-\alpha_*}$ ($\alpha_* = 1.200000$ for $h = 1/3$, $1.333333$ for $h = 1/4$), every error ratio decreases monotonically from $\epsilon = 10^{-1}$ to $10^{-4}$ while $\mu/L$ drops to `6.310e-08` ($h = 1/3$) and `2.154e-11` ($h = 1/4$).
- **Test 3 — Exact 3D FFT Poisson closure & Plancherel bounds:**
  de-aliased high-pass Poisson split (12) `max|pi - pi_rhs| = 7.318e-19`; Plancherel ratios $\|\nabla\pi_{\mathrm{sub}}\|_{L^2}/\|\nabla\cdot\tau_\mu\|_{L^2} = 0.488969 \le 1$ and $\|\nabla\pi_{\mathrm{cross}}\|_{L^2}/\|w^+\cdot\nabla Z^- + w^-\cdot\nabla Z^+\|_{L^2} = 0.650031 \le 1$. Anisotropy sweep from $\epsilon = 1.00000$ down to $0.03125$: $\|\nabla_\perp(\pi - P_\perp^{\mathrm{RMHD}})\|_{L^2}/\|\nabla_\perp P_\perp^{\mathrm{RMHD}}\|_{L^2}$ drops from `0.487841` to `0.014153`, $\|\partial_3\pi\|_{L^2}/\|\nabla_\perp P_\perp^{\mathrm{RMHD}}\|_{L^2}$ drops from `0.432938` to `0.026277`, $\|\nabla_\perp(\pi_T - P_{\perp,T})\|_{L^2}/\|\partial_3 T\|_{L^2}$ drops from `0.250903` to `0.025556` (strictly $\le 0.5$), and $\|\partial_3\pi_T\|_{L^2}/\|\partial_3 T\|_{L^2}$ stays strictly $\le 1.0$ (`0.242052` to `0.577009`).
- **Test 4 — Curved guide-field moving frame vs. frozen axis ($\epsilon = 0.050$, $\theta_{\max} = 0.100 = 2\epsilon$):**
  moving-frame $\|\nabla_\perp^{\mathrm{loc}}\cdot v^+\|_{L^2}/(u_*/\ell) = 0.000881$; moving-frame $\|\partial_{3,\mathrm{loc}}\pi\|_{L^2}/\|\nabla_\perp^{\mathrm{loc}}\pi\|_{L^2} = 0.000083$ vs. frozen-frame `0.057761`; moving-frame $\||B|\partial_{3,\mathrm{loc}} w^+\|_{L^2}/(u_*^2/\ell) = 0.017661$ vs. frozen-frame `1.002342`.
- **Test 5 — Radial compactly supported high-pass Green's kernel & far-field bound:**
  $K^{\mathrm{hi}}_\mu(R) =$ `0.000000e+00` identically for $R/\mu \in \{1.00, 1.05, 1.50, 3.00\}$ (vs. `1.585040e-01` at $R/\mu = 0.25$); far-field integral $\int_R^{10^6} r^{2h-2}\,dr$ decreases with $R$ for $h = 0.2500$ and $0.3333$, diverges logarithmically at $h = 0.5000$, and diverges as $\mu^{2h-1}$ at $h = 0.6667$.
- **Test 6 — Continuity checks:**
  `max angle-rotation derivative err = 2.560e-11`, and exact $h = 1/3$ strain/stress table at $\Delta/\ell \in \{8, 64, 512, 4096\}$.

## References

- Oughton, S., & Matthaeus, W. H. (2020), *Critical Balance and the Physics of MHD Turbulence*, ApJ 897, 37, [arXiv:2006.04677](https://arxiv.org/abs/2006.04677).
- Schekochihin, A. A. (2022), *MHD Turbulence: A Biased Review*, J. Plasma Phys. 88(5), 155880501, [arXiv:2010.00699](https://arxiv.org/abs/2010.00699), [doi:10.1017/S0022377822000721](https://doi.org/10.1017/S0022377822000721).
- Aluie, H. (2017), *Coarse-grained incompressible magnetohydrodynamics: analyzing the turbulent cascades*, New J. Phys. 19, 025008, [arXiv:1701.08692](https://arxiv.org/abs/1701.08692), [doi:10.1088/1367-2630/aa5d2f](https://doi.org/10.1088/1367-2630/aa5d2f).
- Cho, J., & Vishniac, E. T. (2000), *The Anisotropy of Magnetohydrodynamic Alfvénic Turbulence*, ApJ 539, 273, [arXiv:astro-ph/0003403](https://arxiv.org/abs/astro-ph/0003403), [doi:10.1086/309213](https://doi.org/10.1086/309213).
- Goldreich, P., & Sridhar, S. (1995), *Toward a Theory of Interstellar Turbulence. II. Strong Alfvénic Turbulence*, ApJ 438, 763, [doi:10.1086/175121](https://doi.org/10.1086/175121).

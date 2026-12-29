# Two-point image-sector bubbles and a test of one external differential ansatz in self-dual AdS₄

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** The two-point SDYM and SDG bubble kernels have nonzero logarithmic terms in the stated regularization. The direct-term to UV-residue ratios are 1 and 59/78. For the specific sector-wise test, $D_{1|2}=-k_w(2-E\partial_E/2)$, so squaring it predicts $16/9$ in gravity. This excludes a common normalization of the two sectors for this prescription.

The result concerns the two-point kernels and the specified sector-wise test only. No exclusion of expansions with arbitrary AdS-specific terms or of an integrated rule for summed correlators is claimed.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11116#issuecomment-8147579357) identified the inconsistent prefactors and sign in the original draft. This revision supersedes the earlier claims for higher multiplicities. The numbered sections retain their original labels for checking.

## 1. Setup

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

### 1.2 Variation and trace convention

Let $\mathcal K$ be the derivative of the interaction in the equation imposed by the barred field. Vary the two factors of each product separately. The square gives two identical mixed terms, but the two terms of the determinant have no common extra factor two.

- *SDYM:* $\mathcal{K}_{\mathrm{SDYM}}[\Phi_{\mathrm{cl}}]\,\delta\Phi = i\big[\{\Phi_{\mathrm{cl}}, \delta\Phi\}\big]$,
- *SDG:* $\mathcal{K}_{\mathrm{SDG}}[\tilde\varphi_{\mathrm{cl}}]\,\delta\tilde\varphi = -z\big(\partial_w^2\tilde\varphi_{\mathrm{cl}}\,\partial_u^2\delta\tilde\varphi + \partial_u^2\tilde\varphi_{\mathrm{cl}}\,\partial_w^2\delta\tilde\varphi - 2\partial_u\partial_w\tilde\varphi_{\mathrm{cl}}\,\partial_u\partial_w\delta\tilde\varphi\big) - \big(\partial_w\tilde\varphi_{\mathrm{cl}}\,\partial_u\partial_w\delta\tilde\varphi + \partial_u\partial_w\tilde\varphi_{\mathrm{cl}}\,\partial_w\delta\tilde\varphi - \partial_u\tilde\varphi_{\mathrm{cl}}\,\partial_w^2\delta\tilde\varphi - \partial_w^2\tilde\varphi_{\mathrm{cl}}\,\partial_u\delta\tilde\varphi\big)$.

Adopt $H=-\Box$, $G_\eta=H^{-1}$ as in Section 2.2. Multiplication of the entire fluctuation equation by minus one gives $H+\mathcal V$ with $\mathcal V=-\mathcal K$. The field-independent determinant cancels on dividing by its vacuum value. For the ordered complex pair, in the log partition function convention,
$$
 W=-\operatorname{Tr}\log(1+G_\eta\mathcal V)
  =\sum_{m\ge1}\frac{(-1)^m}{m}\operatorname{Tr}[(G_\eta\mathcal V)^m].
$$
Equivalently use $-\operatorname{Tr}\log(1-G_\eta\mathcal K)$. We study the quadratic bubble $+\operatorname{Tr}(G_\eta\mathcal V)^2/2$ with two linear external waves. With Hermitian generators, define $\operatorname{Tr}_{\rm adj}(\operatorname{ad}T^a\operatorname{ad}T^b)=C_A\delta^{ab}$. On plane waves the SDYM variation is $-iX\operatorname{ad}T^a$ and the vertex is $+iX\operatorname{ad}T^a$. The stripped integral below uses X on each leg. Thus the ordered SDYM coefficient in W is $-C_A\delta^{ab}\mathcal I_2/2$. For SDG the variation on the pair is $-z X^2-i(\ell_w-k_w)X$, so the ordered coefficient is $+\mathcal I_2/2$ with Section 6.1 vertices. Two distinct source derivatives sum the two orderings, removing the half for a symmetric kernel. These statements refer to the bubble, with no inference from a single graph to all connected amplitudes.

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

## 5. Two-point SDYM kernel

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
- **On shell.** With the above stripped convention the image-sector sum is
  $$\mathcal{I}_2^{(\eta),\,\mathrm{SDYM}}(k, k; \varepsilon) = \frac{k_w^2\, k}{\pi^2}\left[-\frac{1}{384}\left(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi) - 2\log(2k)\right) - \frac{17}{1152} - \frac{\eta}{64}\right] + O(\varepsilon),$$
The finite rational constants are $+1/1152$ for Dirichlet and $-35/1152$ for Neumann. The logarithm rules out a rational-only description of this kernel. If the expansion also allows unrestricted AdS-specific terms, those terms can absorb the logarithm. No contradiction with such an expansion follows.

## 6. Two-point SDG kernel
### 6.1 Integrand-Level Deformed Differential Double Copy

At each bulk vertex $a$ of a one-loop $m$-gon in scalar SDG (in Weyl-rescaled variables $\tilde\varphi, \bar{\tilde\varphi}$), the linearized fluctuation vertex acting on external mode $e^{i\vec{k}_a\cdot\vec{x} - E_a z_a}$ and incoming loop mode $e^{i\vec\ell_a\cdot\vec{x}} K_\eta(z_{a-1}, z_a; t_a)$ factors identically (`verify_all.py`, `TEST 5`):
$$\mathcal{V}_a^{\mathrm{SDG}} = \hat{X}(K_a, \ell_a)\Big[z_a \hat{X}(K_a, \ell_a) + i(\ell_{a,w} - k_{a,w})\Big] = \hat{X}(K_a, \ell_a)\,\hat{\mathcal{D}}_{K_a|\ell_a},$$
where, using $z_a e^{-E_a z_a} = -\frac{\partial}{\partial E_a} e^{-E_a z_a}$,
$$\hat{\mathcal{D}}_{K_a|\ell_a} = i(\ell_{a,w} - k_{a,w}) - \hat{X}(K_a, \ell_a)\frac{\partial}{\partial E_a}.$$

This differential notation is normal ordered. Move the energy derivative to the far right to act only on the external radial exponential at that vertex, with momentum coefficients held fixed. The direct multiplication formula in the preceding display is the definition. In particular differentiation of the X in the same vertex would introduce a spurious term. Moving the differential operation outside the integral is a separate hypothesis.

### 6.2 Test of one sector-wise ansatz

Performing the exact $(3-2\varepsilon)$-dimensional Gaussian average $\langle \mathcal{V}_1^{\mathrm{SDG}} \mathcal{V}_2^{\mathrm{SDG}} \rangle_{\vec{q}}$ in Schwinger parameters $t_1 = (1-x)T$, $t_2 = xT$ again eliminates all $k_t$-dependence identically and yields a degree-4 polynomial in $(\partial_{z_1}, \partial_{z_2})$ times $k_w^4$ (verified to vanish identically in flat space $z_1, z_2 \in (-\infty, \infty)$, $E_2 = -E_1$ in `TEST 5`). Evaluating the half-space $z_1, z_2 > 0$ integrals yields:

**Theorem 5.** *For the 2-point one-loop all-plus bubble $\mathcal{I}_2^{(\eta),\,\mathrm{SDG}}(E_1, E_2, k; \varepsilon)$ of scalar SDG in $\mathrm{AdS}_4$ under $D = 4 - 2\varepsilon$ boundary-covariant dimensional regularization and homogeneous boundary conditions $\eta \in \{-1, +1\}$:*

1. **Direct-Direct $(+,+)$ Sector:** After integrating out $Z = \frac{z_1+z_2}{2} \in (\frac{|y|}{2}, \infty)$, all $\mathrm{erfc}$ integrals vanish identically and all three powers of $(E_1 + E_2)^{-3}$ cancel completely between $y > 0$ and $y < 0$, leaving the exact $E_1, E_2$-independent boundary term:
   $$\mathcal{I}_{2,(++)}^{\mathrm{SDG}}(E_1, E_2, k) = -\frac{k_w^4\, k}{\pi^2}\int_0^1 dx\,\frac{x(x-1)(3x-5)(3x+2)}{256} = -\frac{59}{7680\pi^2}\, k_w^4\, k.$$
2. **Double-Image $(-,-)$ Sector and Exact UV Pole:** Because the radial factors $z_1 z_2 \sim T$ compensate the two extra derivatives $\partial_{z_1}\partial_{z_2} \sim T^{-1}$, the UV scaling is $T^{-3/2+\varepsilon}$ (identical to SDYM, with zero $T^{-2+\varepsilon}$ pole!). For arbitrary $E_1, E_2 > 0$, the exact $1/\varepsilon$ UV pole is
   $$\left.\mathcal{I}_{2,(--)}^{\mathrm{SDG}}(E_1, E_2, k; \varepsilon)\right|_{1/\varepsilon} = -\frac{13}{2560\pi^2\,\varepsilon}\, k_w^4 (E_1 + E_2),$$
   and at on-shell kinematics $E_1 = E_2 = k$, the exact closed-form evaluation in $D = 4 - 2\varepsilon$ gives:
   $$\mathcal{I}_{2,(--)}^{\mathrm{SDG}}(k, k; \varepsilon) = \frac{k_w^4\, k}{\pi^2}\left[-\frac{13}{1280}\left(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi) - 2\log(2k)\right) - \frac{853}{19200}\right] + O(\varepsilon).$$
3. **Mixed Single-Image $(+,-)+(-,+)$ Sector:** Exact polar $R$-integration proves $c_1^{\mathrm{mix,SDG}}(x) \equiv 0$ (verified to $< 10^{-17}$ in `TEST 5`). Thus the $1/\varepsilon$ UV pole and the accompanying non-rational RG logarithm $+\frac{13}{640\pi^2} k_w^4 k \log(2k)$ are **identical** for both Dirichlet ($\eta = -1$) and Neumann ($\eta = +1$) loop propagators, corresponding to the local boundary counterterm $\delta S_{\mathrm{ct}}^{(2),\,\mathrm{SDG}} \propto \frac{1}{\varepsilon}\int_{z=0} d^3x\,\tilde\varphi\,\partial_z\partial_w^4\tilde\varphi$.

**Two-point convention and test.** In [Gomez et al.](https://arxiv.org/abs/2610.32957), use the definitions of $k_u,X_{1|2},D_{1|2}$ in (10), (17), (22) and the line following (22) (also numbered (2.10), (2.17), (2.22)). At fixed transverse labels take $k_{1w}=k_w$, $k_{2w}=-k_w$, $k_{1t}+k_{2t}=0$, with $E=E_1+E_2$ left independent until after differentiation. Then
$$
 k_{1u}+k_{2u}=iE/2,\qquad
 X_{1|2}=i k_w(k_{1u}+k_{2u})=-k_w E/2,
 \qquad D_{1|2}=k_{2w}-k_{1w}-X_{1|2}\partial_E=-k_w(2-E\partial_E/2).
$$
Test the extra hypothesis that one common constant times the composed operator $D_{1|2}^2$ maps the stripped, integrated SDYM direct and double-image pole coefficients separately to their SDG counterparts. This is a test proposed here. The cited tree-level formula does not assert this loop prescription. On $E^j$ the multiplier is $k_w^2(2-j/2)^2$. For the constant direct term and linear pole the multipliers are $4k_w^2$ and $9k_w^2/4$. At $E=2k$ with $k_w\ne0$ the normalization cancels. The predicted ratio is $16/9$. The computed ratios are
     $$\left.\frac{\mathcal{I}_{2,(++)}}{\operatorname{Res}_{\varepsilon=0}\mathcal{I}_2^{(\eta)}}\right|_{E_1=E_2=k}^{\mathrm{SDYM}} = \frac{-1/384}{-1/384} = \mathbf{1}, \qquad \left.\frac{\mathcal{I}_{2,(++)}}{\operatorname{Res}_{\varepsilon=0}\mathcal{I}_2^{(\eta)}}\right|_{E_1=E_2=k}^{\mathrm{SDG}} = \frac{-59/7680}{-13/1280} = \mathbf{\frac{59}{78}} \neq \frac{16}{9}.$$

This refutes that ansatz. It does not derive such a prescription from the vertex replacements. Mixing of image sectors, contact terms, other differential operators and cancellations at higher multiplicity are outside the test.

The extra checks in the archived script involving other multiplicities are diagnostics only. No summed higher-point theorem is asserted.

## References

1. C. Chowdhury, A. Lipstein, J. Mei, I. Sachs, and P. Vanhove, *Light-cone actions and correlators of self-dual theories in $\mathrm{AdS}_4$*, JHEP 01 (2025) 172, `https://arxiv.org/abs/2411.04172`.
2. H. Gomez, R. Lipinski Jusinskas, A. Lipstein, and C. Lopez-Arcos, *All-multiplicity $\mathrm{AdS}_4$ correlators in the self-dual sector*, `https://arxiv.org/abs/2610.32957`.
3. G. Doran, R. Monteiro, and S. Wikeley, *On the anomaly interpretation of amplitudes in self-dual Yang-Mills and gravity*, JHEP 07 (2024) 139, `https://arxiv.org/abs/2312.13267`.

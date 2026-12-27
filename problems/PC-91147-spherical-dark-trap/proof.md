# Spherical Dark-Trap Barrier to Relative Order $R^{-2/3}$ via Coherent Two-Axis Quadrature Synthesis

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons **PC-91147** (GitHub proposal [#10160](https://github.com/OpenRSI-Foundation/physics-commons/issues/10160))  
**Answer:** **YES.** There exist finite constants $C, R_0 > 0$ such that for every real $R \ge R_0$,
$$1 - \frac{B(R)}{U(R)} \le C R^{-2/3}.$$

---

## 1. Problem Setup and Main Theorem

Equip the unit sphere $S^2 \subset \mathbb{R}^3$ with the normalized surface measure $d\sigma = d\Omega/(4\pi)$. An admissible complex angular spectrum $a \in L^2(S^2, d\sigma; \mathbb{C}^3)$ satisfies
$$s \cdot a(s) = 0 \quad \text{a.e. on } S^2, \qquad \int_{S^2} a(s)\, d\sigma(s) = 0, \qquad \int_{S^2} |a(s)|^2\, d\sigma(s) = 1.$$
Its regular source-free electric phasor (at wavenumber $k = 1$, vanishing at the origin) is
$$E_a(x) = \int_{S^2} a(s)\, e^{i x \cdot s}\, d\sigma(s), \qquad x \in \mathbb{R}^3.$$
For each real radius $R > 0$, set
$$U(R) = \max_{\ell = 0, 1, \ldots} j_\ell(R)^2, \qquad B(R) = \sup_a \min_{\omega \in S^2} |E_a(R\omega)|^2,$$
where $j_\ell(R) = \sqrt{\pi/(2R)}\, J_{\ell + 1/2}(R)$ is the spherical Bessel function of the first kind (DLMF 10.47.E3) and $|\cdot|$ denotes the Hermitian Euclidean norm on $\mathbb{C}^3$.

**Theorem 1 (Affirmative Resolution of PC-91147).**  
*There exist absolute finite constants $C, R_0 > 0$ such that for every real $R \ge R_0$, there exists an admissible spectrum $a \in L^2(S^2, d\sigma; \mathbb{C}^3)$ (with $s \cdot a(s) = 0$ identically on $S^2$, $\int_{S^2} a\, d\sigma = 0$, and $\int_{S^2} |a|^2\, d\sigma = 1$) satisfying*
$$\min_{\omega \in S^2} |E_a(R\omega)|^2 \ge U(R)\bigl(1 - C R^{-2/3}\bigr).$$
*Consequently, $1 - B(R)/U(R) \le C R^{-2/3}$ for all real $R \ge R_0$.*

### Mechanism: Why Two Orthogonal Axes in Complex Quadrature Eliminate the $\log R$ Penalty

In the proposal note by Zhang and Cui (`dark-sphere-bound`, Sections 11–20), a single-axis field using zonal modes $Y_n(\theta_z)$ and $Z_n(\theta_z) = \partial_{\theta_z} Y_n / \sqrt{\lambda_n}$ achieves $1 - B(R)/U(R) \le C' R^{-2/3} \log R$, and any field whose power is concentrated in low azimuthal orders $|m| \le \rho R$ about even one axis suffers a logarithmic penalty $\ge c R^{-2/3} \log(1/\rho)$. The obstruction for a single axis is geometric: $Y_n(\theta_z)^2 + Z_n(\theta_z)^2 \approx 4/(\pi \sin\theta_z)$ has an inverse-square-root caustic at the two poles $\theta_z = 0, \pi$. Compensating this caustic with a single envelope $g(\theta_z) \approx \frac{\sqrt{\pi}}{2}\sqrt{\sin\theta_z}$ produces a non-smooth square-root profile whose degree variance $\sum_\ell (\ell - n)^2 \|b_\ell\|_2^2$ diverges like $\log R$.

We break this obstruction completely by synthesizing **two perpendicular zonal-axis fields** (oriented along $\hat z$ and $\hat x$), modulated by fixed $C^\infty$ complementary envelopes $g_1, g_2 \in C^\infty(S^2; \mathbb{R})$ that each vanish identically on open polar caps around their own axis, and combined in **$90^\circ$ complex phase quadrature** (real field for Axis 1 plus $i$ times a real field for Axis 2):
1. **Zero polar singularities:** On $\operatorname{supp}(g_1)$ we have $\sin\theta_z \ge \sqrt{7}/4 > 1/2$, and on $\operatorname{supp}(g_2)$ we have $\sin\theta_x \ge 1/2$. Because $g_1, g_2 \in C^\infty(S^2)$ are fixed smooth functions independent of $R$, their spherical harmonic truncations $\tilde g_j = \Pi_{\le M} g_j$ at bandwidth $M = \lfloor c_0 R^{1/3} \rfloor$ incur super-polynomially small $C^r$ error $O_N(R^{-N})$, and the resulting degree variance $\sum_\ell (\ell - n)^2 \|\tilde\phi_{j,\ell}\|_2^2$ stays uniformly $O(1)$ as $R \to \infty$.
2. **Exact orthogonality in both input power and pointwise intensity:** Because $\tilde\phi_{1,\ell}$ and $\tilde\phi_{2,\ell}$ are real-valued and combined as $\tilde\phi_{1,\ell} + i \tilde\phi_{2,\ell}$, cross terms between the two axes are purely imaginary at every degree $\ell$ in the input inner product (hence vanish in $\|a\|_{L^2}^2$) AND separate pointwise into real and imaginary parts on the observation sphere ($|E|^2 = |\operatorname{Re} E|^2 + |\operatorname{Im} E|^2$).
3. **Uniform control of TM tangential leakage:** Every TM multipole produces a small tangential gradient term proportional to $(R j_\ell(R))'/(\lambda_\ell j_\ell(R))$. At the maximizing degree $\ell \approx n$, this multiplier vanishes to order $O((1 + |\ell - n|) R^{-2/3})$. Using a three-term polynomial expansion in the Laplacian eigenvalue shift $s_\ell = (\lambda_\ell - \lambda_n)/(2n+1)$ together with the angular-momentum commutator identity $[-\Delta_S, L_a] = 0$, we prove that the entire TM tangential leakage is uniformly bounded by $O(R^{-2/3})$ everywhere on $S^2$.
4. **Consistency with the azimuthal-tail necessary condition:** About every unit axis $e \in S^2$, at least one of $\hat z$ or $\hat x$ makes an angle $\ge \pi/4$ with $e$, so the construction automatically distributes a fixed positive fraction of input power into azimuthal orders $|m_e| \asymp R$ about every axis simultaneously.

---

## 2. Exact Vector Multipole Identities and Plane-Wave Evaluation

Let $\mathcal{H}_\ell(S^2)$ denote the space of spherical harmonics of degree $\ell$ on $S^2$ (eigenfunctions of $-\Delta_S$ with eigenvalue $\lambda_\ell = \ell(\ell+1)$), with orthonormal basis $\{Y_{\ell m}\}_{m=-\ell}^\ell$ in $L^2(S^2, d\sigma)$ satisfying the addition theorem $\sum_{m=-\ell}^\ell |Y_{\ell m}(\omega)|^2 = 2\ell+1$ (DLMF 14.30.E9). By the plane-wave expansion (DLMF 10.60.E7), for every $p_d \in \mathcal{H}_d(S^2)$,
$$\int_{S^2} p_d(s)\, e^{i R \omega \cdot s}\, d\sigma(s) = i^d j_d(R)\, p_d(\omega). \tag{1}$$

For any real scalar harmonic $\phi_\ell \in \mathcal{H}_\ell(S^2; \mathbb{R})$ with $\ell \ge 1$, define the two tangential vector fields on $S^2$:
$$\mathbf{S}(\phi_\ell)(s) := \nabla_S \phi_\ell(s), \qquad \mathbf{T}(\phi_\ell)(s) := s \times \nabla_S \phi_\ell(s).$$

**Lemma 2.1 (Cartesian Harmonic Decomposition and Admissibility).**  
*Let $\phi_\ell \in \mathcal{H}_\ell(S^2; \mathbb{R})$ with $\ell \ge 1$, and let $H_\ell(x) = r^\ell \phi_\ell(x/r)$ ($r = |x|$) be its homogeneous harmonic extension to $\mathbb{R}^3$. Then:*
1. $s \cdot \mathbf{S}(\phi_\ell)(s) = s \cdot \mathbf{T}(\phi_\ell)(s) = 0$ *for every $s \in S^2$.*
2. *Every Cartesian component of $\mathbf{T}(\phi_\ell)$ belongs to $\mathcal{H}_\ell(S^2; \mathbb{R})$. In particular, $\int_{S^2} \mathbf{T}(\phi_\ell)\, d\sigma = 0$ for all $\ell \ge 1$.*
3. *Define $Q_{\ell-1}(x) := \nabla H_\ell(x)$ and $Q_{\ell+1}(x) := x H_\ell(x) - \frac{r^2}{2\ell+1}\nabla H_\ell(x)$. Then the Cartesian components of $Q_{\ell-1}$ and $Q_{\ell+1}$ are homogeneous harmonic polynomials of degrees $\ell - 1$ and $\ell + 1$, respectively, and on $S^2$ ($r = 1$),*
   $$\mathbf{S}(\phi_\ell)(s) = \frac{\ell+1}{2\ell+1} Q_{\ell-1}(s) - \ell\, Q_{\ell+1}(s). \tag{2}$$
   *In particular, $\int_{S^2} \mathbf{S}(\phi_\ell)\, d\sigma = 0$ for all $\ell \ge 2$.*

*Proof.* Statement (1) is immediate because $\nabla_S \phi_\ell(s) \perp s$. For (2), on $S^2$ we have $\mathbf{T}(\phi_\ell)(s) = (s \times \nabla H_\ell)(s)$, and each component of $x \times \nabla$ is an infinitesimal generator of $SO(3)$, which preserves homogeneity degree $\ell$ and commutes with $\Delta_{\mathbb{R}^3}$; hence $\mathbf{T}(\phi_\ell) \in \mathcal{H}_\ell(S^2; \mathbb{R}^3)$, which is orthogonal to constants for $\ell \ge 1$.

For (3), $\Delta_{\mathbb{R}^3}(\partial_k H_\ell) = \partial_k \Delta_{\mathbb{R}^3} H_\ell = 0$, so $Q_{\ell-1}$ is homogeneous harmonic of degree $\ell - 1$. Next, using Euler's homogeneous function identity $(x \cdot \nabla) \partial_k H_\ell = (\ell - 1)\partial_k H_\ell$ and $\Delta_{\mathbb{R}^3}(r^2) = 6$,
$$\Delta_{\mathbb{R}^3}\!\left(x_k H_\ell - \frac{r^2}{2\ell+1}\partial_k H_\ell\right) = 2\partial_k H_\ell - \frac{6 + 4(\ell - 1)}{2\ell+1}\partial_k H_\ell = 0.$$
Thus $Q_{\ell+1}$ is homogeneous harmonic of degree $\ell + 1$. On $S^2$, $\nabla H_\ell(s) = \ell \phi_\ell(s)\, s + \nabla_S \phi_\ell(s)$ and $s \phi_\ell(s) = Q_{\ell+1}(s) + \frac{1}{2\ell+1} Q_{\ell-1}(s)$. Eliminating $s \phi_\ell(s)$ from $\nabla_S \phi_\ell(s) = Q_{\ell-1}(s) - \ell s \phi_\ell(s)$ yields (2). For $\ell \ge 2$, both $\ell - 1 \ge 1$ and $\ell + 1 \ge 3$ are positive, so $\int_{S^2} \mathbf{S}(\phi_\ell)\, d\sigma = 0$. $\square$

**Lemma 2.2 (Exact $L^2$ Orthogonality).**  
*For any $\phi_\ell \in \mathcal{H}_\ell(S^2; \mathbb{R})$ and $\psi_{\ell'} \in \mathcal{H}_{\ell'}(S^2; \mathbb{R})$ with $\ell, \ell' \ge 1$,*
$$\int_{S^2} \mathbf{S}(\phi_\ell) \cdot \mathbf{S}(\psi_{\ell'})\, d\sigma = \int_{S^2} \mathbf{T}(\phi_\ell) \cdot \mathbf{T}(\psi_{\ell'})\, d\sigma = \lambda_\ell \delta_{\ell \ell'} \int_{S^2} \phi_\ell \psi_{\ell'}\, d\sigma, \tag{3}$$
$$\int_{S^2} \mathbf{S}(\phi_\ell) \cdot \mathbf{T}(\psi_{\ell'})\, d\sigma = 0. \tag{4}$$

*Proof.* Integration by parts on $S^2$ gives $\int \nabla_S \phi_\ell \cdot \nabla_S \psi_{\ell'}\, d\sigma = \int \phi_\ell (-\Delta_S \psi_{\ell'})\, d\sigma = \lambda_{\ell'} \int \phi_\ell \psi_{\ell'}\, d\sigma = \lambda_\ell \delta_{\ell \ell'} \int \phi_\ell \psi_{\ell'}\, d\sigma$. Since $s \perp \nabla_S \phi_\ell$ and $|s| = 1$, $(s \times \nabla_S \phi_\ell) \cdot (s \times \nabla_S \psi_{\ell'}) = \nabla_S \phi_\ell \cdot \nabla_S \psi_{\ell'}$ pointwise, establishing (3). For (4), extend $\psi_{\ell'}$ radially as $\tilde\psi(x) = \psi_{\ell'}(x/|x|)$ on $\mathbb{R}^3 \setminus \{0\}$. Then $V(x) = x \times \nabla \tilde\psi(x)$ is tangent to every sphere $r S^2$, restricts to $\mathbf{T}(\psi_{\ell'})$ on $S^2$, and satisfies $\operatorname{div}_{\mathbb{R}^3} V = (\nabla \times x) \cdot \nabla \tilde\psi - x \cdot (\nabla \times \nabla \tilde\psi) = 0$. Since $V$ has zero radial component, its surface divergence vanishes identically: $\operatorname{div}_S \mathbf{T}(\psi_{\ell'}) = 0$. Integrating by parts on $S^2$ gives $\int \nabla_S \phi_\ell \cdot \mathbf{T}(\psi_{\ell'})\, d\sigma = -\int \phi_\ell \operatorname{div}_S \mathbf{T}(\psi_{\ell'})\, d\sigma = 0$. $\square$

**Lemma 2.3 (Exact Plane-Wave Action on $\mathbf{S}$ and $\mathbf{T}$).**  
*For every $\phi_\ell \in \mathcal{H}_\ell(S^2; \mathbb{R})$ ($\ell \ge 1$) and every $R > 0$, $\omega \in S^2$,*
$$E_{\mathbf{T}(\phi_\ell)}(R\omega) = i^\ell j_\ell(R)\, \omega \times \nabla_S \phi_\ell(\omega), \tag{5}$$
$$E_{\mathbf{S}(\phi_\ell)}(R\omega) = i^{\ell - 1}\!\left[ \frac{\lambda_\ell j_\ell(R)}{R}\, \phi_\ell(\omega)\, \omega + \frac{(R j_\ell(R))'}{R}\, \nabla_S \phi_\ell(\omega) \right]. \tag{6}$$

*Proof.* Equation (5) follows directly from Lemma 2.1(2) and (1). For (6), apply (1) to each term of (2) and use $i^{\ell+1} = -i^{\ell-1}$:
$$E_{\mathbf{S}(\phi_\ell)}(R\omega) = i^{\ell - 1}\!\left[ \frac{\ell+1}{2\ell+1} j_{\ell-1}(R)\, Q_{\ell-1}(\omega) + \ell\, j_{\ell+1}(R)\, Q_{\ell+1}(\omega) \right].$$
Substituting $Q_{\ell-1}(\omega) = \ell \phi_\ell(\omega)\omega + \nabla_S \phi_\ell(\omega)$ and $Q_{\ell+1}(\omega) = \frac{\ell+1}{2\ell+1}\phi_\ell(\omega)\omega - \frac{1}{2\ell+1}\nabla_S \phi_\ell(\omega)$ gives:
- Radial coefficient of $i^{\ell-1}\phi_\ell(\omega)\omega$:
  $$\frac{\ell(\ell+1)}{2\ell+1}\bigl(j_{\ell-1}(R) + j_{\ell+1}(R)\bigr) = \frac{\lambda_\ell j_\ell(R)}{R},$$
  by the spherical Bessel recurrence $j_{\ell-1}(R) + j_{\ell+1}(R) = \frac{2\ell+1}{R} j_\ell(R)$ (DLMF 10.51.E1).
- Tangential coefficient of $i^{\ell-1}\nabla_S \phi_\ell(\omega)$:
  $$\frac{\ell+1}{2\ell+1} j_{\ell-1}(R) - \frac{\ell}{2\ell+1} j_{\ell+1}(R) = \left(\frac{\ell}{2\ell+1} j_{\ell-1}(R) - \frac{\ell+1}{2\ell+1} j_{\ell+1}(R)\right) + \frac{j_{\ell-1}(R) + j_{\ell+1}(R)}{2\ell+1} = j_\ell'(R) + \frac{j_\ell(R)}{R} = \frac{(R j_\ell(R))'}{R},$$
  by DLMF 10.51.E1–E2. This proves (6). $\square$

---

## 3. Uniform Radial Bessel Estimates in the Transition Band

Let $u_* \approx 1.01879297$ be the smallest positive root of $\operatorname{Ai}'(-u) = 0$ (DLMF 9.9), put $a_* := 2^{-1/3} u_* \approx 0.80861652$, and define
$$F(t) := 2^{1/3}\operatorname{Ai}(-2^{1/3} t).$$
By the Airy differential equation $\operatorname{Ai}''(z) = z \operatorname{Ai}(z)$ (DLMF 9.2.E1), $F(a_*) > 0$, $F'(a_*) = 0$, and $F''(a_*)/F(a_*) = -2^{2/3} u_* < 0$; moreover $F^2$ attains its unique global maximum on $\mathbb{R}$ at $t = a_*$ (see Zhang–Cui Section 5: on $u > 0$, $(\operatorname{Ai}(-u)^2 + \operatorname{Ai}'(-u)^2/u)' = -\operatorname{Ai}'(-u)^2/u^2 \le 0$).

For any real $R > 0$, define the center degree
$$n := \operatorname{round}(R - a_* R^{1/3} - 1/2)$$
(using either tie-break rule). Write $\nu = \ell + 1/2$, $t_\ell := (R - \nu) R^{-1/3}$, and $k := \ell - n$, so that $t_\ell = t_n - k R^{-1/3}$ with $|t_n - a_*| \le \frac{1}{2} R^{-1/3}$.

**Lemma 3.1 (Uniform Transition-Band Bounds, Including Maximizer Switches).**  
*There exist absolute constants $c_0 \in (0, 1/2)$, $C_1 > 0$, and $R_0 \ge 100$ such that for every real $R \ge R_0$ and every integer $\ell = n + k$ with $|k| \le c_0 R^{1/3}$:*
1. $\ell \ge 2$, $j_\ell(R) > 0$, *and* $j_\ell(R)^2 \ge \frac{1}{2} U(R)$;
2. $\dfrac{U(R)}{j_\ell(R)^2} \le 1 + C_1 R^{-2/3}(1 + k^2)$;
3. $\dfrac{R^2}{\lambda_\ell} \le 1 + C_1 R^{-2/3}(1 + k^2)$ *and* $\dfrac{\lambda_\ell}{\lambda_n} \le 2$.

*Proof.* Set $\varepsilon := R^{-2/3}$ and $z := R/\nu = (1 - t_\ell \varepsilon)^{-1}$. In Olver's uniform large-order expansion (DLMF 10.20.4),
$$J_\nu(\nu z) = \left(\frac{4\zeta}{1 - z^2}\right)^{1/4}\!\left( \frac{\operatorname{Ai}(\nu^{2/3}\zeta)}{\nu^{1/3}} + O\bigl(\nu^{-5/3}\bigr) \right) \tag{7}$$
uniformly for bounded $|t_\ell| \le T$, where $\zeta(z)$ (DLMF 10.20.2–3) is real-analytic near $z = 1$ with $\zeta(z) = 2^{1/3}(1 - z) + O((1-z)^2)$ and $(4\zeta/(1-z^2))^{1/4} = 2^{1/3} + O(1-z)$. Multiplying (7) by $R^{1/3}$ gives
$$R^{1/3} J_\nu(R) = A_0(t_\ell, \varepsilon) + O(R^{-4/3}), \qquad A_0(t, \varepsilon) := \left(\frac{4\zeta(z)}{1 - z^2}\right)^{1/4} (1 - t\varepsilon)^{-1/3} \operatorname{Ai}\!\bigl(\nu^{2/3}\zeta(z)\bigr), \tag{8}$$
where $\nu^{2/3}\zeta(z) = -2^{1/3} t + O(\varepsilon)$ is $C^\infty$ in $(t, \varepsilon)$ near $(a_*, 0)$, so $A_0(t, \varepsilon)$ is $C^\infty$ on $\{|t - a_*| \le 1, |\varepsilon| \le \varepsilon_0\}$ with $A_0(t, 0) = F(t)$.

Outside $|t_\ell| \le T$ (for fixed large $T$), the Schläfli integral representation (DLMF 10.9.E6) yields $R^{1/3}|J_\nu(R)| \le C T^{-1/4} + O(R^{-2/3})$ by stationary-phase / integration by parts (Zhang–Cui Section 6), so all maximizers of $j_\ell(R)^2$ lie in $|t_\ell - a_*| \le c_0$ for large $R$, and $U(R) = \frac{\pi}{2} R^{-5/3}(F(a_*)^2 + O(\varepsilon))$. Choose $c_0 \in (0, 1/2)$ small enough that $F(t)^2 \ge \frac{2}{3} F(a_*)^2$ for $|t - a_*| \le 2 c_0$. By Taylor expansion of $F(t)^2$ around $a_*$ (where $(F^2)'(a_*) = 0$ and $(F^2)''(a_*) < 0$), for $|t_\ell - a_*| \le c_0 + \frac{1}{2} R^{-1/3}$ we have $F(t_\ell)^2 / F(a_*)^2 = 1 - O((t_\ell - a_*)^2) \ge 1 - C(1 + k^2)\varepsilon$, which together with (8) yields (1) and (2) uniformly for all real $R \ge R_0$ (including transitions where $j_n(R) = j_{n+1}(R)$).

For (3), write $\ell = R - a_* R^{1/3} + k + O(1)$. For $|k| \le c_0 R^{1/3}$ and large $R$,
$$\frac{R^2}{\lambda_\ell} = \left(1 - \frac{a_* R^{1/3} - k + O(1)}{R}\right)^{-2} = 1 + 2 a_* R^{-2/3} - \frac{2k}{R} + O(R^{-4/3} + k^2 R^{-2}).$$
Since $|2k/R| \le (1 + k^2) R^{-1} \le (1 + k^2) R^{-2/3}$ and $k^2 R^{-2} \le k^2 R^{-2/3}$, we obtain $R^2/\lambda_\ell \le 1 + C_1 R^{-2/3}(1 + k^2)$, and clearly $\lambda_\ell/\lambda_n \to 1$, so $\lambda_\ell/\lambda_n \le 2$ for $R \ge R_0$. $\square$

**Lemma 3.2 (Three-Term Polynomial Approximation of the TM Leakage Multiplier).**  
*For $|\ell - n| \le c_0 R^{1/3}$, define*
$$W_\ell := \frac{\sqrt{\lambda_n}\,(R j_\ell(R))'}{\lambda_\ell\, j_\ell(R)}, \qquad s_\ell := \frac{\lambda_\ell - \lambda_n}{2n + 1} = k + \frac{k^2}{2n + 1}.$$
*There exists an absolute constant $C_2 > 0$ such that for every real $R \ge R_0$, there exist real numbers $\gamma_0(R), \gamma_1(R), \gamma_2(R)$ satisfying*
$$|\gamma_0| \le C_2 R^{-2/3}, \qquad |\gamma_1| \le C_2 R^{-2/3}, \qquad |\gamma_2| \le C_2 R^{-1}, \tag{9}$$
*and for every integer $\ell = n + k$ with $|k| \le c_0 R^{1/3}$,*
$$\left| W_\ell - \bigl(\gamma_0 + \gamma_1 s_\ell + \gamma_2 s_\ell^2\bigr) \right| \le C_2 (1 + |k|^3) R^{-4/3}. \tag{10}$$

*Proof.* Using the exact spherical Bessel recurrences from Lemma 2.3 (DLMF 10.51.E1–E2),
$$\frac{(R j_\ell(R))'}{R j_\ell(R)} = \frac{\ell+1}{2\ell+1}\frac{j_{\ell-1}(R)}{j_\ell(R)} - \frac{\ell}{2\ell+1}\frac{j_{\ell+1}(R)}{j_\ell(R)} = \frac{j_{\ell-1}(R) - j_{\ell+1}(R)}{2 j_\ell(R)} + \frac{1}{2R}, \tag{11}$$
since $\frac{1}{2}(j_{\ell-1} - j_{\ell+1}) + \frac{1}{2(2\ell+1)}(j_{\ell-1} + j_{\ell+1}) = \frac{\ell+1}{2\ell+1} j_{\ell-1} - \frac{\ell}{2\ell+1} j_{\ell+1}$.

Set $h := R^{-1/3}$ (so $\varepsilon = h^2$). For $|k| \le c_0 R^{1/3}$ and $R \ge R_0$, the three arguments $t_{\ell \pm 1} = t_\ell \mp h$ and $t_\ell$ all lie in $|t - a_*| \le \frac{3}{2} c_0$, where $A_0(t, \varepsilon) \ge c > 0$ is $C^\infty$. Substituting (8) into the central difference in (11) yields
$$\frac{j_{\ell-1}(R) - j_{\ell+1}(R)}{2 j_\ell(R)} = \frac{A_0(t_\ell + h, h^2) - A_0(t_\ell - h, h^2)}{2 A_0(t_\ell, h^2)} + O(R^{-4/3}).$$
By Taylor's theorem for the $C^\infty$ function $A_0(\cdot, h^2)$ at step $h$,
$$\frac{A_0(t + h, h^2) - A_0(t - h, h^2)}{2 A_0(t, h^2)} = h\, \Psi(t, h^2) + \frac{h^3}{6}\, \Upsilon(t, h^2) + O(h^5),$$
where $\Psi(t, \varepsilon) := \partial_t A_0(t, \varepsilon)/A_0(t, \varepsilon)$ and $\Upsilon(t, \varepsilon) := \partial_t^3 A_0(t, \varepsilon)/A_0(t, \varepsilon)$ are $C^\infty$ on $\{|t - a_*| \le \frac{3}{2} c_0, |\varepsilon| \le \varepsilon_0\}$. Crucially, $\Psi(t, 0) = F'(t)/F(t)$ vanishes at $t = a_*$; since $|t_n - a_*| \le h/2$, we have $|\Psi(t_n, h^2)| \le C h$, and therefore
$$\bigl|h\,\Psi(t_n, h^2)\bigr| \le C h^2 = C R^{-2/3}.$$
Now expand $h\,\Psi(t_n - k h, h^2)$ to order $k^2$ around $k = 0$ and $\frac{h^3}{6}\Upsilon(t_n - k h, h^2)$ to order $k^0$:
$$\frac{j_{\ell-1}(R) - j_{\ell+1}(R)}{2 j_\ell(R)} = \tilde\gamma_0 + \tilde\gamma_1 k + \tilde\gamma_2 k^2 + O\bigl((1 + |k|^3) h^4\bigr),$$
where $\tilde\gamma_0 = h\Psi(t_n, h^2) + \frac{h^3}{6}\Upsilon(t_n, h^2) = O(R^{-2/3})$, $\tilde\gamma_1 = -h^2 \partial_t \Psi(t_n, h^2) = O(R^{-2/3})$, $\tilde\gamma_2 = \frac{1}{2} h^3 \partial_t^2 \Psi(t_n, h^2) = O(R^{-1})$, and $h^4 = R^{-4/3}$.

Finally, $W_\ell = \frac{R \sqrt{\lambda_n}}{\lambda_\ell}\bigl(\frac{j_{\ell-1} - j_{\ell+1}}{2 j_\ell} + \frac{1}{2R}\bigr)$. Since $\lambda_\ell = \lambda_n + (2n+1) s_\ell$, we have $\frac{R\sqrt{\lambda_n}}{\lambda_\ell} = \frac{R}{\sqrt{\lambda_n}} + O(|k| R^{-1})$ with $\frac{R}{\sqrt{\lambda_n}} = 1 + O(R^{-2/3})$. Setting
$$\gamma_0 := \frac{R}{\sqrt{\lambda_n}}\!\left(\tilde\gamma_0 + \frac{1}{2R}\right), \qquad \gamma_1 := \frac{R}{\sqrt{\lambda_n}}\, \tilde\gamma_1, \qquad \gamma_2 := \frac{R}{\sqrt{\lambda_n}}\, \tilde\gamma_2,$$
we immediately obtain (9). Every difference incurred by replacing $k$ with $s_\ell = k + k^2/(2n+1)$ and $\frac{R\sqrt{\lambda_n}}{\lambda_\ell}$ with $\frac{R}{\sqrt{\lambda_n}}$ is bounded by
$$O\bigl(|k| R^{-1} \cdot (R^{-2/3} + |k| R^{-2/3} + k^2 R^{-1})\bigr) + O\bigl(R^{-2/3} \cdot k^2 R^{-1} + R^{-1} \cdot |k|^3 R^{-1}\bigr) = O\bigl((1 + |k|^3) R^{-5/3}\bigr),$$
which is strictly smaller than $O((1 + |k|^3) R^{-4/3})$, proving (10). $\square$

---

## 4. Polar Oscillation and Angular-Momentum Derivative Bounds

Let $Y_n(\theta) := Y_{n,0}(\theta) = \sqrt{2n+1}\, P_n(\cos\theta)$ denote the normalized zonal spherical harmonic of degree $n$ (DLMF 14.30.E1).

**Lemma 4.1 (Uniform Polar Asymptotics and Derivatives on $\sin\theta \ge 1/2$).**  
*For every integer $n \ge 4$ and every $\theta \in [\pi/6, 5\pi/6]$ (equivalently $\sin\theta \ge 1/2$):*
1. $$Y_n(\theta)^2 + \frac{Y_n'(\theta)^2}{\lambda_n} = \frac{4}{\pi \sin\theta}\bigl(1 + O(n^{-1})\bigr); \tag{12}$$
2. *For every fixed integer $r \ge 0$, $|\partial_\theta^r Y_n(\theta)| \le C_r n^r$ uniformly on $\theta \in [\pi/6, 5\pi/6]$.*

*Proof.* Set $z(\theta) := \sqrt{\sin\theta}\, Y_n(\theta)$. Since $Y_n'' + \cot\theta\, Y_n' + \lambda_n Y_n = 0$, direct differentiation gives the Sturm–Liouville ODE
$$z''(\theta) + p(\theta)^2 z(\theta) = 0, \qquad p(\theta)^2 := \left(n + \frac{1}{2}\right)^2 + \frac{1}{4\sin^2\theta}.$$
Let $V(\theta) := \bigl(z(\theta),\, z'(\theta)/p(\theta)\bigr)^{\mathsf T}$. Then
$$V' = p\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix} V - \begin{pmatrix} 0 & 0 \\ 0 & p'/p \end{pmatrix} V,$$
so $\frac{d}{d\theta}|V(\theta)|^2 = -2 (p'/p) (z'/p)^2$, whence $\bigl|\frac{d}{d\theta}\log|V(\theta)|\bigr| \le |p'(\theta)/p(\theta)|$. On $[\pi/6, 5\pi/6]$, $p(\theta)$ is monotone on each side of $\pi/2$ and
$$\int_{\min(\theta, \pi/2)}^{\max(\theta, \pi/2)} \left|\frac{p'(t)}{p(t)}\right| dt = \left|\log\frac{p(\theta)}{p(\pi/2)}\right| = \frac{1}{2}\log\!\left(1 + \frac{\cot^2\theta}{4(n+1/2)^2 + 1}\right) = O(n^{-2}).$$
Thus $|V(\theta)|^2 = |V(\pi/2)|^2 (1 + O(n^{-2}))$. At the equator $\theta = \pi/2$, by Ferrers' value (DLMF 14.5.E1) and Stirling's formula:
- If $n = 2m$ is even, $z'(\pi/2) = 0$ and $z(\pi/2)^2 = (2n+1) 4^{-n} \binom{n}{m}^2 = \frac{4}{\pi}(1 + O(n^{-1}))$.
- If $n = 2m + 1$ is odd, $z(\pi/2) = 0$, $P_n'(0) = n P_{n-1}(0)$, and $p(\pi/2) = n + 1/2 + O(n^{-1})$, so $(z'(\pi/2)/p(\pi/2))^2 = \frac{n^2(2n+1)}{(2n-1)p(\pi/2)^2} Y_{n-1}(\pi/2)^2 = \frac{4}{\pi}(1 + O(n^{-1}))$.

Hence $|V(\theta)|^2 = \frac{4}{\pi}(1 + O(n^{-1}))$ uniformly on $[\pi/6, 5\pi/6]$. Finally, $z'/p = (\sqrt{\sin\theta}\, Y_n' + \frac{\cos\theta}{2\sqrt{\sin\theta}} Y_n)/p$ differs from $\sqrt{\sin\theta}\, Y_n'/\sqrt{\lambda_n}$ by $O(n^{-1})$, since $p/\sqrt{\lambda_n} = 1 + O(n^{-2})$ and $|\cot\theta| \le \sqrt{3}$. Squaring and dividing by $\sin\theta$ yields (12).

Part (2) follows for $r = 0, 1$ directly from (12). For $r \ge 2$, differentiate the Legendre ODE $Y_n'' = -\cot\theta\, Y_n' - \lambda_n Y_n$ inductively $(r-2)$ times; since all derivatives of $\cot\theta$ are bounded on $[\pi/6, 5\pi/6]$, induction on $r$ gives $|\partial_\theta^r Y_n(\theta)| \le C_r n^r$. $\square$

Next, let $L_1, L_2, L_3$ be the three real infinitesimal rotation vector fields on $S^2$:
$$L_1 = y\partial_z - z\partial_y, \qquad L_2 = z\partial_x - x\partial_z, \qquad L_3 = x\partial_y - y\partial_x.$$
They satisfy four exact identities on $C^\infty(S^2)$:
- $(L_1 f, L_2 f, L_3 f) = \omega \times \nabla_S f(\omega)$, hence $\sum_{a=1}^3 |L_a f(\omega)|^2 = |\nabla_S f(\omega)|^2$;
- $L_1^2 + L_2^2 + L_3^2 = \Delta_S$;
- $[-\Delta_S, L_a] = 0$, so each $L_a$ maps $\mathcal{H}_d(S^2) \to \mathcal{H}_d(S^2)$ and is skew-adjoint on $L^2(S^2, d\sigma)$;
- $\|L_a h_d\|_{L^2}^2 \le \sum_{b=1}^3 \|L_b h_d\|_{L^2}^2 = \int |\nabla_S h_d|^2 d\sigma = \lambda_d \|h_d\|_{L^2}^2$ for $h_d \in \mathcal{H}_d(S^2)$.

For any multi-index $\alpha = (a_1, \dots, a_r) \in \{1, 2, 3\}^r$ of length $|\alpha| = r$, write $L^\alpha := L_{a_1} \cdots L_{a_r}$.

**Lemma 4.2 (Global Harmonic Derivative Bounds).**  
*For every $h_d \in \mathcal{H}_d(S^2)$ ($d \ge 0$) and every multi-index $\alpha \in \{1, 2, 3\}^r$,*
$$\|L^\alpha h_d\|_{L^\infty(S^2)} \le \sqrt{2d + 1}\, \lambda_d^{|\alpha|/2}\, \|h_d\|_{L^2(S^2)}, \qquad \|\nabla_S h_d\|_{L^\infty(S^2)} \le \sqrt{(2d + 1)\lambda_d}\, \|h_d\|_{L^2(S^2)}. \tag{13}$$

*Proof.* For any $w \in \mathcal{H}_d(S^2)$, expand $w = \sum_m c_m Y_{dm}$; Cauchy–Schwarz and the addition theorem $\sum_m |Y_{dm}(\omega)|^2 = 2d+1$ give $\|w\|_{L^\infty} \le \sqrt{2d+1}\,\|w\|_{L^2}$. Applying this to $w = L^\alpha h_d \in \mathcal{H}_d(S^2)$ and iterating $\|L_a v\|_{L^2} \le \lambda_d^{1/2} \|v\|_{L^2}$ yields the first inequality in (13). For the gradient bound, $\sum_m |\nabla_S Y_{dm}(\omega)|^2$ is rotation-invariant on $S^2$ and integrates to $\sum_m \lambda_d = (2d+1)\lambda_d$, so Cauchy–Schwarz gives $|\nabla_S h_d(\omega)|^2 \le (2d+1)\lambda_d \|h_d\|_{L^2}^2$. $\square$

---

## 5. Smooth Two-Axis Partition of Unity and Harmonic Truncation

Fix a standard even $C^\infty$ transition function $\psi \in C^\infty([-1, 1]; [0, 1])$ such that $\psi(z) = 0$ for $|z| \le 1/2$ and $\psi(z) = 1$ for $|z| \ge 3/4$: concretely, for $|z| \in (1/2, 3/4)$ put $t = 4(|z| - 1/2) \in (0, 1)$ and $\psi(z) = e^{-1/t}/(e^{-1/t} + e^{-1/(1-t)})$. On $S^2$ with Cartesian coordinates $\omega = (x, y, z)$, define
$$\chi_1(\omega) := \cos\!\left(\frac{\pi}{2}\psi(z)\right), \qquad \chi_2(\omega) := \sin\!\left(\frac{\pi}{2}\psi(z)\right),$$
$$g_1(\omega) := \frac{\sqrt{\pi}}{2} (1 - z^2)^{1/4} \chi_1(\omega), \qquad g_2(\omega) := \frac{\sqrt{\pi}}{2} (1 - x^2)^{1/4} \chi_2(\omega). \tag{14}$$

Let $\theta_1 = \theta_z = \arccos z$ and $\theta_2 = \theta_x = \arccos x$ be the polar angles about the two perpendicular axes $\hat e_1 = \hat z$ and $\hat e_2 = \hat x$. Observe three exact geometric facts:
1. $\chi_1(\omega)^2 + \chi_2(\omega)^2 \equiv 1$ everywhere on $S^2$.
2. $\operatorname{supp}(g_1) \subset \{|z| \le 3/4\}$, on which $\sin\theta_1 = \sqrt{1 - z^2} \ge \sqrt{7}/4 > 1/2$.
3. $\operatorname{supp}(g_2) \subset \{|z| \ge 1/2\}$, on which $x^2 \le x^2 + y^2 = 1 - z^2 \le 3/4$, hence $\sin\theta_2 = \sqrt{1 - x^2} \ge 1/2$.

Because $(1 - z^2)^{1/4}$ is smooth on $\{|z| < 1\}$ and $(1 - x^2)^{1/4}$ is smooth on $\{|x| < 1\}$, **both $g_1$ and $g_2$ belong to $C^\infty(S^2; \mathbb{R})$ and are completely independent of $R$ and $n$.**

Expand $g_j = \sum_{d=0}^\infty h_{j,d}$ with $h_{j,d} = \Pi_d g_j \in \mathcal{H}_d(S^2; \mathbb{R})$ ($j = 1, 2$). For each $R \ge R_0$, fix the truncation degree
$$M := \lfloor c_0 R^{1/3} \rfloor, \qquad \tilde g_j := \sum_{d=0}^M h_{j,d}, \qquad (j = 1, 2),$$
where $c_0 \in (0, 1/2)$ is the constant from Lemma 3.1.

**Lemma 5.1 (Super-Polynomial Harmonic Decay and Truncation Error).**  
*For $j \in \{1, 2\}$, every multi-index $\alpha \in \{1, 2, 3\}^r$, and every integer $q \ge 1$:*
1. $\|L^\alpha h_{j,d}\|_{L^\infty(S^2)} \le C_{r, q} (1 + d)^{-q}$ *for all $d \ge 0$;*
2. $\|L^\alpha (g_j - \tilde g_j)\|_{L^\infty(S^2)} \le C_{r, N} R^{-N}$ *for every $N > 0$ (in particular, $\|L^\alpha(g_j - \tilde g_j)\|_{L^\infty} \le C R^{-10}$ for all $|\alpha| \le 5$).*

*Proof.* Since $L^\alpha$ commutes with $-\Delta_S$ and $\Pi_d$, integration by parts on $S^2$ yields for any integer $s \ge 1$ and $d \ge 1$:
$$\|L^\alpha h_{j,d}\|_{L^2} = \|\Pi_d (L^\alpha g_j)\|_{L^2} = \frac{\|\Pi_d((-\Delta_S)^s L^\alpha g_j)\|_{L^2}}{\lambda_d^s} \le \frac{\|(-\Delta_S)^s L^\alpha g_j\|_{L^2}}{d^{2s}}.$$
Applying Lemma 4.2 to $w = L^\alpha h_{j,d} \in \mathcal{H}_d$ gives $\|L^\alpha h_{j,d}\|_{L^\infty} \le \sqrt{2d+1}\, d^{-2s} \|(-\Delta_S)^s L^\alpha g_j\|_{L^2}$. Taking $s$ sufficiently large proves (1), and summing over $d > M = \lfloor c_0 R^{1/3} \rfloor$ gives $\|L^\alpha(g_j - \tilde g_j)\|_{L^\infty} \le C_{r, q} M^{1-q} \le C_{r, N} R^{-N}$ upon choosing $q \ge 3N + 1$. $\square$

Now define the two real-valued target scalar functions
$$Y_n^{(1)}(\omega) := Y_n(\theta_z), \qquad Y_n^{(2)}(\omega) := Y_n(\theta_x), \qquad u_j(\omega) := \tilde g_j(\omega)\, Y_n^{(j)}(\omega) \quad (j = 1, 2),$$
and decompose $u_j$ into spherical harmonics: $u_j = \sum_{\ell=0}^\infty \tilde\phi_{j, \ell}$ with $\tilde\phi_{j, \ell} = \Pi_\ell u_j \in \mathcal{H}_\ell(S^2; \mathbb{R})$.

**Lemma 5.2 (Exact Bandwidth and Super-Polynomial Spectral Localization of $u_j$).**  
*For $j \in \{1, 2\}$:*
1. $\tilde\phi_{j, \ell} \equiv 0$ *whenever $|\ell - n| > M$.*
2. *For every integer $q \ge 1$, there exists a constant $C_q > 0$ independent of $R$ and $n$ such that*
   $$\|\tilde\phi_{j, n+k}\|_{L^2(S^2)} \le C_q (1 + |k|)^{-q} \qquad \text{for all } |k| \le M. \tag{15}$$

*Proof.* For any $h_{j,d} \in \mathcal{H}_d(S^2)$, the product $h_{j,d} Y_n^{(j)}$ is the restriction to $S^2$ of a polynomial of degree $n + d$ on $\mathbb{R}^3$, so $\Pi_\ell(h_{j,d} Y_n^{(j)}) = 0$ for all $\ell > n + d$. Conversely, if $\ell < n - d$, then for every $w_\ell \in \mathcal{H}_\ell(S^2)$, the product $h_{j,d} w_\ell$ has degree $\ell + d < n$ and is therefore orthogonal to $Y_n^{(j)} \in \mathcal{H}_n(S^2)$, giving $\Pi_\ell(h_{j,d} Y_n^{(j)}) = 0$. Thus $\Pi_\ell(h_{j,d} Y_n^{(j)}) = 0$ whenever $|\ell - n| > d$.

Since $\tilde g_j = \sum_{d=0}^M h_{j,d}$, statement (1) follows immediately. Moreover, for any $k = \ell - n$ with $|k| \le M$, only terms with $d \ge |k|$ contribute to $\tilde\phi_{j, n+k}$:
$$\|\tilde\phi_{j, n+k}\|_{L^2} = \left\| \Pi_{n+k}\!\left(\sum_{d=|k|}^M h_{j,d} Y_n^{(j)}\right) \right\|_{L^2} \le \sum_{d=|k|}^M \|h_{j,d}\|_{L^\infty} \underbrace{\|Y_n^{(j)}\|_{L^2}}_{= 1} \le \sum_{d=|k|}^\infty C_{0, q+2} (1 + d)^{-q-2} \le C_q (1 + |k|)^{-q},$$
using Lemma 5.1(1). $\square$

---

## 6. Synthesis of the Coherent Quadrature Spectrum and Exact Input Power

For each real $R \ge R_0$, define the unnormalized complex angular spectrum $a^{\mathrm{unnorm}} = a_{\mathrm{TM}} + a_{\mathrm{TE}}$ on $S^2$ by
$$a_{\mathrm{TM}}(s) := \sum_{|\ell - n| \le M} \frac{R}{i^{\ell - 1} \lambda_\ell j_\ell(R)}\, \nabla_S \bigl(\tilde\phi_{1,\ell}(s) + i\,\tilde\phi_{2,\ell}(s)\bigr), \tag{16}$$
$$a_{\mathrm{TE}}(s) := \sum_{|\ell - n| \le M} \frac{1}{i^\ell j_\ell(R)\sqrt{\lambda_n}}\, s \times \nabla_S \bigl(\tilde\phi_{1,\ell}(s) + i\,\tilde\phi_{2,\ell}(s)\bigr). \tag{17}$$
By Lemma 3.1(1), every index $\ell$ in the sum satisfies $\ell \ge 2$ and $j_\ell(R) > 0$. By Lemma 2.1, $s \cdot a^{\mathrm{unnorm}}(s) = 0$ identically on $S^2$ and $\int_{S^2} a^{\mathrm{unnorm}}(s)\, d\sigma(s) = 0$.

**Proposition 6.1 (Exact Input Power and Upper Bound).**  
*The squared $L^2$ norm $P := \int_{S^2} |a^{\mathrm{unnorm}}(s)|^2\, d\sigma(s)$ equals*
$$P = \sum_{j=1}^2 \sum_{|\ell - n| \le M} \frac{1}{j_\ell(R)^2}\left(\frac{R^2}{\lambda_\ell} + \frac{\lambda_\ell}{\lambda_n}\right) \|\tilde\phi_{j,\ell}\|_{L^2(S^2)}^2, \tag{18}$$
*and satisfies*
$$U(R)\, P \le 1 + C_3 R^{-2/3} \tag{19}$$
*for an absolute constant $C_3 > 0$ independent of $R \ge R_0$.*

*Proof.* By Lemma 2.2, $a_{\mathrm{TM}}$ is orthogonal to $a_{\mathrm{TE}}$ in $L^2(S^2; \mathbb{C}^3)$, and distinct degrees $\ell \ne \ell'$ are mutually orthogonal within both $a_{\mathrm{TM}}$ and $a_{\mathrm{TE}}$. At each fixed degree $\ell$, $\tilde\phi_{1,\ell}$ and $\tilde\phi_{2,\ell}$ are real-valued, so
$$\int_{S^2} |\nabla_S (\tilde\phi_{1,\ell} + i \tilde\phi_{2,\ell})|^2\, d\sigma = \lambda_\ell \bigl(\|\tilde\phi_{1,\ell}\|_{L^2}^2 + \|\tilde\phi_{2,\ell}\|_{L^2}^2\bigr),$$
with zero cross term between Axis 1 and Axis 2. The same identity holds for $s \times \nabla_S (\tilde\phi_{1,\ell} + i\tilde\phi_{2,\ell})$. Since $|i^{\ell-1}| = |i^\ell| = 1$, summing over $|\ell - n| \le M$ yields (18) exactly.

Next, multiply (18) by $U(R)$ and apply Lemma 3.1(2)–(3): for every $|\ell - n| \le M$,
$$\frac{U(R)}{j_\ell(R)^2}\left(\frac{R^2}{\lambda_\ell} + \frac{\lambda_\ell}{\lambda_n}\right) \le \bigl(1 + C_1 R^{-2/3}(1 + k^2)\bigr)\!\left(1 + \frac{\lambda_\ell}{\lambda_n} + C_1 R^{-2/3}(1 + k^2)\right) \le \left(1 + \frac{\lambda_\ell}{\lambda_n}\right) + C' R^{-2/3}(1 + k^2),$$
where we used $\lambda_\ell/\lambda_n \le 2$ and $R^{-2/3}(1 + k^2) \le 1 + c_0^2 \le 2$ for $|k| \le c_0 R^{1/3}$. Summing over $j = 1, 2$ and $|k| \le M$, and applying Parseval together with Lemma 5.2 (with $q = 4$), we obtain
$$U(R)\, P \le \sum_{j=1}^2 \int_{S^2}\!\left(u_j(\omega)^2 + \frac{|\nabla_S u_j(\omega)|^2}{\lambda_n}\right) d\sigma(\omega) + C'' R^{-2/3}. \tag{20}$$
By Proposition 7.1 below, the integrand in (20) equals $1 + O(R^{-1})$ uniformly on $S^2$, so the integral equals $1 + O(R^{-1})$. This proves (19). $\square$

---

## 7. Uniform Pointwise Intensity Floor and Proof of Theorem 1

Apply Lemma 2.3 to (16)–(17). Because $\tilde\phi_{j,\ell}$ vanishes for $|\ell - n| > M$ (Lemma 5.2(1)), the electric field $E_{a^{\mathrm{unnorm}}}(R\omega)$ splits cleanly into radial and tangential components:
$$E_{a^{\mathrm{unnorm}}}(R\omega) = \bigl(u_1(\omega) + i\, u_2(\omega)\bigr)\,\omega + \left(\frac{\omega \times \nabla_S u_1(\omega)}{\sqrt{\lambda_n}} + E_{\mathrm{TM}, 1}^{\mathrm{tan}}(\omega)\right) + i\left(\frac{\omega \times \nabla_S u_2(\omega)}{\sqrt{\lambda_n}} + E_{\mathrm{TM}, 2}^{\mathrm{tan}}(\omega)\right), \tag{21}$$
where the TM tangential leakage vectors are **real-valued** and given by
$$E_{\mathrm{TM}, j}^{\mathrm{tan}}(\omega) := \frac{1}{\sqrt{\lambda_n}} \sum_{|\ell - n| \le M} W_\ell\, \nabla_S \tilde\phi_{j,\ell}(\omega) \qquad (j = 1, 2), \tag{22}$$
with $W_\ell = \sqrt{\lambda_n}(R j_\ell(R))'/(\lambda_\ell j_\ell(R))$ as in Lemma 3.2. Because $\omega \perp T_\omega S^2$ and every term in (21) is either purely real ($j = 1$) or purely imaginary ($j = 2$), the Hermitian squared norm separates **exactly** with zero cross terms between Axis 1 and Axis 2:
$$|E_{a^{\mathrm{unnorm}}}(R\omega)|^2 = \sum_{j=1}^2 \left( u_j(\omega)^2 + \left|\frac{\omega \times \nabla_S u_j(\omega)}{\sqrt{\lambda_n}} + E_{\mathrm{TM}, j}^{\mathrm{tan}}(\omega)\right|^2 \right). \tag{23}$$

**Proposition 7.1 (Uniform Asymptotics of the Ideal Intensity).**  
*Uniformly for all $\omega \in S^2$ and $R \ge R_0$,*
$$\sum_{j=1}^2 \left( u_j(\omega)^2 + \frac{|\nabla_S u_j(\omega)|^2}{\lambda_n} \right) = 1 + O(R^{-1}), \qquad \left|\frac{\omega \times \nabla_S u_j(\omega)}{\sqrt{\lambda_n}}\right| = \frac{|\nabla_S u_j(\omega)|}{\sqrt{\lambda_n}} \le C. \tag{24}$$

*Proof.* Write $u_j = g_j Y_n^{(j)} + e_j$, where $e_j := (\tilde g_j - g_j) Y_n^{(j)}$. By Lemma 4.2 and Lemma 5.1(2),
$$\|e_j\|_{L^\infty} \le \|\tilde g_j - g_j\|_{L^\infty} \sqrt{2n+1} \le C R^{-9.5},$$
$$\frac{1}{\sqrt{\lambda_n}} \|\nabla_S e_j\|_{L^\infty} \le \frac{1}{\sqrt{\lambda_n}}\Bigl(\|\nabla_S(\tilde g_j - g_j)\|_{L^\infty}\sqrt{2n+1} + \|\tilde g_j - g_j\|_{L^\infty}\sqrt{(2n+1)\lambda_n}\Bigr) \le C R^{-9.5}.$$
For the main term $g_j Y_n^{(j)}$, note that $\nabla_S(g_j Y_n^{(j)})/\sqrt{\lambda_n} = g_j \nabla_S Y_n^{(j)}/\sqrt{\lambda_n} + Y_n^{(j)} \nabla_S g_j/\sqrt{\lambda_n}$. Outside $\operatorname{supp}(g_j)$, both $g_j$ and $\nabla_S g_j$ vanish identically. On $\operatorname{supp}(g_j)$, we have $\sin\theta_j \ge 1/2$, so Lemma 4.1 gives $|Y_n^{(j)}| \le C$, $|\nabla_S Y_n^{(j)}|/\sqrt{\lambda_n} = |\partial_{\theta_j} Y_n^{(j)}|/\sqrt{\lambda_n} \le C$, and
$$Y_n^{(j)}(\omega)^2 + \frac{|\nabla_S Y_n^{(j)}(\omega)|^2}{\lambda_n} = \frac{4}{\pi \sin\theta_j}\bigl(1 + O(n^{-1})\bigr).$$
Because $|\nabla_S g_j| \le C$ and $n \asymp R$, $|Y_n^{(j)} \nabla_S g_j|/\sqrt{\lambda_n} = O(R^{-1})$ everywhere on $S^2$. Multiplying by $g_j(\omega)^2 = \frac{\pi}{4}\sin\theta_j\, \chi_j(\omega)^2$ yields
$$u_j(\omega)^2 + \frac{|\nabla_S u_j(\omega)|^2}{\lambda_n} = \chi_j(\omega)^2 + O(R^{-1})$$
uniformly on $S^2$. Summing over $j = 1, 2$ and using $\chi_1^2 + \chi_2^2 \equiv 1$ gives (24). $\square$

**Proposition 7.2 (Uniform $O(R^{-2/3})$ Bound on TM Tangential Leakage).**  
*There exists an absolute constant $C_4 > 0$ such that for all $R \ge R_0$ and $j \in \{1, 2\}$,*
$$\sup_{\omega \in S^2} \bigl|E_{\mathrm{TM}, j}^{\mathrm{tan}}(\omega)\bigr| \le C_4 R^{-2/3}. \tag{25}$$

*Proof.* Substitute the three-term expansion $W_\ell = \gamma_0 + \gamma_1 s_\ell + \gamma_2 s_\ell^2 + \hat r_\ell$ from Lemma 3.2 into (22), where $|\gamma_0|, |\gamma_1| \le C_2 R^{-2/3}$, $|\gamma_2| \le C_2 R^{-1}$, and $|\hat r_\ell| \le C_2 (1 + |k|^3) R^{-4/3}$. Define the self-adjoint differential operator $D_n := \frac{-\Delta_S - \lambda_n}{2n+1}$. Because $D_n \tilde\phi_{j,\ell} = s_\ell \tilde\phi_{j,\ell}$ and $\tilde\phi_{j,\ell} \equiv 0$ for $|\ell - n| > M$, we have the exact operator identity
$$E_{\mathrm{TM}, j}^{\mathrm{tan}}(\omega) = \sum_{p=0}^2 \gamma_p\, \frac{1}{\sqrt{\lambda_n}}\, \nabla_S \bigl(D_n^p u_j\bigr)(\omega) + \frac{1}{\sqrt{\lambda_n}} \sum_{|\ell - n| \le M} \hat r_\ell\, \nabla_S \tilde\phi_{j,\ell}(\omega). \tag{26}$$

**Remainder sum:** By Lemma 4.2, Lemma 3.1(3), and Lemma 5.2 (with $q = 10$),
$$\left\|\frac{1}{\sqrt{\lambda_n}} \sum_{|\ell - n| \le M} \hat r_\ell\, \nabla_S \tilde\phi_{j,\ell}\right\|_{L^\infty} \le \sum_{|k| \le M} C_2 (1 + |k|^3) R^{-4/3} \sqrt{\frac{\lambda_{n+k}}{\lambda_n}}\sqrt{2(n+k)+1}\, \|\tilde\phi_{j,n+k}\|_{L^2} \le C R^{-4/3} R^{1/2} \sum_{k \in \mathbb{Z}} (1 + |k|)^{-7} \le C' R^{-5/6}.$$

**Differential terms ($p = 0, 1, 2$):** Recall that $-\Delta_S = -(L_1^2 + L_2^2 + L_3^2)$ and $[-\Delta_S, L_a] = 0$, so for EVERY multi-index $\beta$, $L^\beta Y_n^{(j)}$ remains an eigenfunction of $-\Delta_S$ with eigenvalue $\lambda_n$! Applying the Leibniz rule $L_a^2(f w) = (L_a^2 f) w + 2(L_a f)(L_a w) + f(L_a^2 w)$ gives the exact identity
$$D_n\bigl(f\, L^\beta Y_n^{(j)}\bigr) = -\frac{1}{2n+1} \sum_{a=1}^3 \Bigl( (L_a^2 f)\, L^\beta Y_n^{(j)} + 2 (L_a f)\, L_a L^\beta Y_n^{(j)} \Bigr)$$
for every $f \in C^\infty(S^2)$ and every $\beta$. By induction on $p \in \{0, 1, 2\}$, each component $L_c\bigl(D_n^p(f Y_n^{(j)})\bigr)/\sqrt{\lambda_n}$ ($c \in \{1, 2, 3\}$) is a finite linear combination (with absolute integer coefficients) of terms of the form
$$\frac{1}{\sqrt{\lambda_n}\, (2n+1)^p}\, \bigl(L^{\alpha'} f\bigr)\, \bigl(L^{\beta'} Y_n^{(j)}\bigr), \qquad |\alpha'| \le 2p + 1 \le 5,\quad |\beta'| \le p + 1 \le 3. \tag{27}$$
Since $|\nabla_S F| = \bigl(\sum_{c=1}^3 |L_c F|^2\bigr)^{1/2}$, we split $u_j = g_j Y_n^{(j)} + (\tilde g_j - g_j) Y_n^{(j)}$ and bound (27) for each part:
- For $f = \tilde g_j - g_j$: Lemma 4.2 gives $\|L^{\beta'} Y_n^{(j)}\|_{L^\infty} \le \sqrt{2n+1}\, \lambda_n^{|\beta'|/2} \le C n^{p + 3/2}$, while Lemma 5.1(2) gives $\|L^{\alpha'}(\tilde g_j - g_j)\|_{L^\infty} \le C R^{-10}$ for $|\alpha'| \le 5$. Dividing by $\sqrt{\lambda_n}(2n+1)^p \asymp n^{p+1}$ yields $O(R^{-9.5})$.
- For $f = g_j$: Outside $\operatorname{supp}(g_j)$, $L^{\alpha'} g_j \equiv 0$. On $\operatorname{supp}(g_j)$, we have $\sin\theta_j \ge 1/2$. In polar coordinates $(\theta_1, \phi_1)$ about $\hat z$, $L_3 = \partial_{\phi_1}$, $L_1 = -\sin\phi_1\,\partial_{\theta_1} - \cot\theta_1\cos\phi_1\,\partial_{\phi_1}$, and $L_2 = \cos\phi_1\,\partial_{\theta_1} - \cot\theta_1\sin\phi_1\,\partial_{\phi_1}$, all of whose coefficients and derivatives are smooth and bounded on $\sin\theta_1 \ge 1/2$. Hence every $L^{\beta'} Y_n^{(1)}$ ($|\beta'| \le 3$) is a bounded smooth linear combination of $\partial_{\theta_1}^r Y_n(\theta_1)$ ($0 \le r \le 3$) on $\sin\theta_1 \ge 1/2$, so Lemma 4.1(2) yields $|L^{\beta'} Y_n^{(1)}| \le C n^{|\beta'|} \le C n^{p+1}$ on $\operatorname{supp}(g_1)$. By $SO(3)$ rotation invariance ($\hat z \mapsto \hat x$), the identical bound $|L^{\beta'} Y_n^{(2)}| \le C n^{p+1}$ holds on $\operatorname{supp}(g_2)$. Dividing by $\sqrt{\lambda_n}(2n+1)^p \asymp n^{p+1}$ yields $O(1)$.

Thus $\frac{1}{\sqrt{\lambda_n}}\|\nabla_S(D_n^p u_j)\|_{L^\infty} \le C$ for $p = 0, 1, 2$. Substituting into (26) with $|\gamma_0|, |\gamma_1| \le C_2 R^{-2/3}$ and $|\gamma_2| \le C_2 R^{-1}$ gives
$$\|E_{\mathrm{TM}, j}^{\mathrm{tan}}\|_{L^\infty} \le C R^{-2/3} + C' R^{-5/6} \le C_4 R^{-2/3}. \qquad \square$$

*Proof of Theorem 1.* Combining (23), Proposition 7.1, and Proposition 7.2, for every $\omega \in S^2$ and $R \ge R_0$:
$$\begin{aligned}
|E_{a^{\mathrm{unnorm}}}(R\omega)|^2
&\ge \sum_{j=1}^2 \left(u_j(\omega)^2 + \frac{|\nabla_S u_j(\omega)|^2}{\lambda_n} - 2 \frac{|\nabla_S u_j(\omega)|}{\sqrt{\lambda_n}} |E_{\mathrm{TM}, j}^{\mathrm{tan}}(\omega)|\right) \\
&\ge 1 - C_5 R^{-2/3}.
\end{aligned}$$
Set $\hat a := a^{\mathrm{unnorm}} / \sqrt{P}$ (where $P > 0$ by (18) and $U(R) P \le 1 + C_3 R^{-2/3}$ by Proposition 6.1). Then $\hat a$ is admissible ($s \cdot \hat a \equiv 0$, $\int \hat a\, d\sigma = 0$, $\int |\hat a|^2 d\sigma = 1$), and for every $\omega \in S^2$,
$$\frac{|E_{\hat a}(R\omega)|^2}{U(R)} = \frac{|E_{a^{\mathrm{unnorm}}}(R\omega)|^2}{U(R)\, P} \ge \frac{1 - C_5 R^{-2/3}}{1 + C_3 R^{-2/3}} \ge 1 - (C_3 + C_5) R^{-2/3}.$$
Therefore $1 - B(R)/U(R) \le C R^{-2/3}$ for all real $R \ge R_0$ with $C = C_3 + C_5$. $\blacksquare$

---

## 8. Closed-Form Asymptotic Power Constant and Independent Numerical Verification

### 8.1 Asymptotic Constant and Azimuthal-Order Structure

From (18) and the Airy curvature $F''(a_*)/F(a_*) = -2^{2/3} u_* \approx -1.617233$, the input power excess of any smooth two-axis quadrature envelope pair $(g_1, g_2)$ satisfies (at integer-aligned peaks $\theta_R = 0$)
$$\lim_{R \to \infty} R^{2/3}\bigl(U(R) P - 1\bigr) = a_* + 2 \cdot 2^{2/3} u_* \sum_{j=1}^2 \int_{S^2} \frac{2}{\pi \sin\theta_j}\, |\partial_{\theta_j} g_j(\omega)|^2\, d\sigma(\omega).$$
(The term $a_* \approx 0.8086$ comes from $R^2/\lambda_n = 1 + 2 a_* R^{-2/3} + O(R^{-1})$ weighting half of the total intensity; the second term comes from the Airy curvature multiplying the total degree variance $\mathrm{var}_\infty = \sum_{j=1}^2 \sum_k k^2 \|\phi_{j, n+k}\|_{L^2}^2$. At maximizer switches $|\theta_R| = 1/2$, an extra $2^{2/3} u_*/4 \approx 0.404$ enters.)

For the symmetric $p = 3/2$ two-axis envelope pair
$$g_1(\omega) = \frac{\sqrt{\pi}}{2} \frac{1 - z^2}{\sqrt{(1 - z^2)^{3/2} + (1 - x^2)^{3/2}}}, \qquad g_2(\omega) = \frac{\sqrt{\pi}}{2} \frac{1 - x^2}{\sqrt{(1 - z^2)^{3/2} + (1 - x^2)^{3/2}}},$$
the asymptotic degree variance is $\mathrm{var}_\infty \approx 0.6330$, predicting $R^{2/3}(U P - 1) \to 2.856$.

### 8.2 Summary of Independent Numerical Verification (`verify_all.py`)

All algebraic identities, analytic estimates, and asymptotic scalings are independently checked by `verify_all.py` (5 test suites, output recorded in `verification_output.txt`):

1. **Suite 1 — Direct 2D vector plane-wave integration audit (no multipole shortcut):** Explicitly constructs $a(s) \in \mathbb{C}^3$ on a 2D Gauss–Legendre $\times$ uniform grid on $S^2$ for both the $C^\infty$ proof family ($R = 32, 64, 96$) and the $p = 3/2$ family ($R = 32, 64$), confirming transversality $\max |s \cdot a|/\max|a| \le 2.4 \times 10^{-15}$, darkness $|\int a\, d\sigma|/\sqrt{P} \le 6.1 \times 10^{-15}$, exact power identity $|P_{\mathrm{direct}}/P_{\mathrm{formula}} - 1| \le 2.3 \times 10^{-12}$, and direct 2D plane-wave integration $\max |E_{\mathrm{direct}}(R\omega) - E_{\mathrm{multipole}}(R\omega)| \le 4.7 \times 10^{-12}$ across 12 random asymmetric directions.
2. **Suite 2 — Bessel estimates and Lemma 3.2 across regular and maximizer-switch radii ($R = 200$ to $50000$):** Confirms $j_\ell(R)^2/U(R) \ge 0.674$, quadratic loss constant $\le 2.85$, and Lemma 3.2 constants $|\gamma_0| R^{2/3} \le 0.83$, $|\gamma_1| R^{2/3} \le 1.73$ (converging to $2^{2/3} u_* = 1.617$), $|\gamma_2| R \le 1.18$, and remainder constant $\le 1.62$ across both regular radii and exact switch radii $j_n(R) = j_{n+1}(R)$.
3. **Suite 3 — Polar oscillation and derivative bounds (Lemma 4.1):** For $n = 64, 256, 1024, 4096$ on $\sin\theta \ge 1/2$, confirms $n \max |(\pi\sin\theta/4)(Y_n^2 + Y_n'^2/\lambda_n) - 1| \le 0.86$ and $\max |\partial_\theta^r Y_n|/n^r \le 1.64$ for $r = 0, 1, 2, 3$ (matching $\sqrt{8/\pi} \approx 1.596$).
4. **Suite 4 — $C^\infty$ proof family scaling up to $R = 6144$:** Verifies super-polynomial harmonic decay of $g_1$ and bounded degree variance approaching $\mathrm{var}_\infty \approx 3.588$ (asymptotic power constant $12.41$).
5. **Suite 5 — Sharp finite-radius scaling ($p = 3/2$ family, $R = 96$ to $3072$) and multi-axis azimuthal tails:** Confirms flat scaled deficit $R^{2/3} D_R(a) \in [3.19, 4.00]$ over a $32\times$ range of $R$, reaching $B(3072)/U(3072) \approx 0.9849$ with $R^{2/3}(U P - 1) = 2.8565$ (matching the theoretical limit $2.856$ to 4 significant digits) and TM leakage bounded by $2.54\, R^{-2/3}$. At $R = 64$, the Cartesian azimuthal-order tail $T_e(\hat a, 0.1)$ exceeds $0.45$ along $\hat z$ and $\hat x$, $0.94$ along $\hat y$, and $0.91$ along $(1,1,1)/\sqrt{3}$, directly satisfying Zhang and Cui's necessary condition.

---

## References

- X. Zhang and Z. Cui, *A spherical light barrier around a dark point*, Physics Commons proposal PC-91147 (`#10160`), pinned repository `https://github.com/DelicateNorman/dark-sphere-bound/tree/d3c7a46f299da20877b990fd0dc967a758946a1d`.
- F. Dai and J. Ran, *Uniformly bounded real orthonormal bases of spherical harmonics and spherical polynomials*, `https://arxiv.org/abs/2612.12442v1`.
- NIST Digital Library of Mathematical Functions (DLMF): Airy functions `https://dlmf.nist.gov/9.2`, `https://dlmf.nist.gov/9.9`; Bessel Schläfli integral `https://dlmf.nist.gov/10.9`; uniform large-order Airy expansions `https://dlmf.nist.gov/10.20`; spherical Bessel definitions, recurrences, and plane-wave expansion `https://dlmf.nist.gov/10.47`, `https://dlmf.nist.gov/10.51`, `https://dlmf.nist.gov/10.60`; Ferrers functions and spherical harmonics `https://dlmf.nist.gov/14.5`, `https://dlmf.nist.gov/14.30`.

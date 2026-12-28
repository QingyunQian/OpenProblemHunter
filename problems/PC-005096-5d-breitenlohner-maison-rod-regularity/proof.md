# Regularity Criteria and Forward Breitenlohner–Maison Reconstruction from Five-Dimensional Rod Data (`PC-5096`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary

We solve Physics Commons problem **PC-5096** (*Regularity criteria for forward Breitenlohner–Maison reconstruction from five-dimensional rod data*) by establishing a complete, closed-form, algebraic forward pipeline from five-dimensional asymptotically flat rod data and ADM charges to the normalized Breitenlohner–Maison (BM) monodromy matrix $\mathcal{M}(w)$—both in the minimal $\mathrm{SL}(3,\mathbb{R})/\mathrm{SO}(2,1)$ vacuum coset and in its canonical $\mathrm{SO}(4,4)/[\mathrm{SO}(2,2)\times\mathrm{SO}(2,2)]$ supergravity embedding of Sakamoto–Tomizawa (`arXiv:2510.02093`)—together with an exact monodromy-level criterion for conical balance of arbitrary finite axis rods and complete regularity characterizations for 3-rod (Myers–Perry $S^3$), 4-rod (black ring $S^1\times S^2$ and vacuum black lens $L(n,1)$), and general $N$-pole multi-finite-rod spacetimes.

Our four main results are:

1. **Theorem 1 (Master Algebraic Bridge):** For any five-dimensional asymptotically flat, stationary, bi-axisymmetric vacuum spacetime with $N$ rod corners $z_1 < \dots < z_N$ (in standard Weyl–Papapetrou coordinates $\rho_{\mathrm{LT}} = 2\rho$, $z_{\mathrm{LT}} = 2z$, so the BM poles lie at $w_a = z_a/2$), the normalized $\mathrm{SL}(3,\mathbb{R})/\mathrm{SO}(2,1)$ BM monodromy matrix $\mathcal{M}_3(w)$ in the Euler-angle reduction $(\phi,\psi) = (\tilde\phi+\tilde\psi,\tilde\phi-\tilde\psi)$ is linked to the symmetric unimodular boundary transfer matrix $F_L(k) = -C^{-1} Q_1(k)^T$ of Lucietti–Tomlinson (`arXiv:2008.12761`) by the exact polynomial congruence
   $$\eta_3\,\mathcal{M}_3(w) \;=\; G(w)^T \bigl(-F_L(2w)^{-1}\bigr) G(w), \qquad G(w) \;=\; \begin{pmatrix} 1 & 0 & 0 \\ 0 & 2 & 2(w + c_0) \\ 0 & 0 & -\tfrac{1}{2} \end{pmatrix},$$
   with $\eta_3 = \mathrm{diag}(-1,1,-1)$ and unique asymptotic shift constant $c_0 = \frac{1}{4}(S_0{}^0 + 2S_1{}^1 - 2 z_N)$, which is conversely recovered purely from the Laurent expansion $\mathcal{M}_3(w)^{-1}\eta_3 = Y_{\mathrm{sym}} + T^{(1)} w^{-1} + T^{(2)} w^{-2} + O(w^{-3})$ via $c_0 = -T^{(1)}_{12} - T^{(2)}_{22}$. The dual Euler reduction $\tilde\psi \mapsto -\tilde\psi$ yields $\mathcal{M}_3^{(-)}(w)$ by replacing $F_L(2w) \mapsto J_- F_L(2w) J_-$ with $J_- = \mathrm{diag}(1,1,-1)$.

2. **Theorem 2 (Closed-Form Forward Residue Prescription and $\mathrm{SO}(4,4)$ Uplift):** For any solution of the algebraic boundary moduli equations $F_L(k)^T = F_L(k)$ determined by ADM charges $(M, J_1, J_2)$ and rod data $\{w_a, v_a\}$, the normalized monodromy $\mathcal{M}_3(w) = Y_3 + \sum_{j=1}^N \frac{A_j^{(3)}}{w-w_j}$ and its inverse $\mathcal{M}_3(w)^{-1} = Y_3^{-1} - \sum_{j=1}^N \frac{B_j^{(3)}}{w-w_j}$ have strictly simple poles at $w_j = z_j/2$ with explicit, closed-form rank-1 residues $A_j^{(3)}, B_j^{(3)}$ given by finite matrix products of the rod transition matrices. All coset identities ($\det \mathcal{M}_3(w) \equiv 1$, $\mathcal{M}_3^\sharp = \mathcal{M}_3$, $A_j^{(3)} B_j^{(3)} = 0$, residue compatibility, and exact ADM charge matrix $Q = Y_3^{-1}\sum_j A_j^{(3)}$) hold automatically. Moreover, the $8\times 8$ $\mathrm{SO}(4,4)$ monodromy matrix $\mathcal{M}_{\mathrm{SO}(4,4)}(w)$ of `arXiv:2510.02093` is obtained by the exact block embedding placing $A_j^{(3)}$ in block $(1,4,7)$, $-P B_j^{(3)T} P^T$ in block $(3,5,8)$, and $0$ in $(2,6)$, proving why $\operatorname{rank}(A_j^{(8)}) = 2$ and $\Gamma^{(a)} = \Gamma^{(b)} = 0$ for every 5D vacuum solution.

3. **Theorem 3 (Monodromy Principal-Minor Theorem for Conical Balance and Surface Gravity):** Let $A_j^{(3)} = \alpha_j a_j a_j^T \eta_3$, $B_j^{(3)} = \beta_j \eta_3 b_j b_j^T$ be any rank-1 factorization of the monodromy residues, and define the constant $N\times N$ monodromy Gram matrix
   $$\mathbf{K}_{kl} \;:=\; \begin{cases} -\tilde{\gamma}_k & (k = l), \quad \text{where } \mathcal{M}_{\mathrm{reg}}(w_k)\eta_3 b_k = \tilde{\gamma}_k \alpha_k a_k, \\[4pt] \dfrac{a_k^T b_l}{w_l - w_k} & (k \neq l), \end{cases}$$
   and the scale-invariant principal-minor ratio $\mathcal{R}_m := \det(\mathbf{K}_{[1..m-1]})\det(\mathbf{K}_{[m..N]})/\det(\mathbf{K})$ for every rod $I_m = (w_{m-1}, w_m)$ ($m = 1,\dots,N+1$). Then:
   - **Semi-infinite axes ($m=1, N+1$):** $\mathcal{R}_1 = \mathcal{R}_{N+1} = 1$ identically (automatic asymptotic balance $c_L = c_R = 1$ with $k_{\mathrm{BM}} = (-1)^N/\det\mathbf{K}$).
   - **Every finite axis rod $I_m$ with primitive rod vector $v_m = (p_m, q_m) \in \mathbb{Z}^2$:**
     $$c_m^2 \;:=\; \lim_{\rho\to 0^+,\, z\in I_m} \frac{\rho^2 e^{2\nu_{5D}}}{|v_m|^2} \;=\; \frac{\mathcal{R}_m^{(+)}}{(p_m + q_m)^2} \quad (p_m + q_m \neq 0), \qquad c_m^2 \;=\; \frac{\mathcal{R}_m^{(-)}}{(p_m - q_m)^2} \quad (p_m - q_m \neq 0).$$
     Since $\gcd(p_m, q_m) = 1$, at least one of $p_m \pm q_m$ is nonzero for every primitive vector, so **conical balance on $I_m$ is tested purely algebraically on the monodromy data via $\mathcal{R}_m^{(+)} = (p_m + q_m)^2$ (resp. $\mathcal{R}_m^{(-)} = (p_m - q_m)^2$)**, without solving the bulk 2D PDEs.
   - **Every nondegenerate horizon rod $I_h$ with angular velocities $(\Omega_1^h, \Omega_2^h)$ and surface gravity $\kappa_h > 0$:**
     $$\mathcal{R}_h^{(\pm)} \;=\; -\frac{(\Omega_1^h \pm \Omega_2^h)^2}{\kappa_h^2}, \qquad \kappa_h^2 \;=\; -\frac{(\Omega_1^h \pm \Omega_2^h)^2}{\mathcal{R}_h^{(\pm)}} > 0 \quad (\Omega_1^h \pm \Omega_2^h \neq 0).$$
   - Independently, we prove exact equivalence with the corner-residue jump ratio $c_a^2 / c_{a+1}^2 = -r_{a+1}^- / r_a^+$ at axis-axis corners (noting the square on $c_a^2/c_{a+1}^2$ when rods are unbalanced).

4. **Theorem 4 (Compatible Input Domains and Smoothness of Riemann–Hilbert Reconstruction for Classes I, II, and III):**
   - **Direct local regularity & reduction-ergosurface lemma:** We prove directly from the algebraic Riemann–Hilbert factorization $M_3(\rho, z) = Y_3 + Y_3 \sum_{k,l} t_k^{-1}\eta_3 b_k (\Gamma^{-1})_{kl} a_l^T \eta_3$ that $M_3(0, z) = \mathcal{M}_3(z)$ on $I_L$, that $M_3$ and $e^{2\nu_{\mathrm{ST}}}$ depend smoothly on $(\rho^2, z)$ along every rod and solve the 5D vacuum Einstein equations $R_{MN} = 0$, and that the zero locus $\mathcal{S}_\psi = \{\det\Gamma(\rho, z) = 0\}$ surrounding a rotating horizon with $\Omega_1 + \Omega_2 \neq 0$ coincides identically with the $(t,\psi)$-reduction ergosurface $\{\det\mathcal{H} = 0\}$, cancelling cleanly in $e^{2\nu_{5D}} = e^{2\nu_{\mathrm{ST}}}/(-\det\mathcal{H}) > 0$ and covered smoothly by a 3-direction Killing atlas.
   - **Class I (3-rod connected nondegenerate horizon, $S^3$ topology, $N = 2$):** Exact compatible input domain $M > 0, |j_1| + |j_2| < 1$ (equivalently $\ell_H > 0, (J_1, J_2) \in \mathbb{R}^2$, or $M > 0, |\omega_1|<1, |\omega_2|<1$). The forward monodromy and RH factorization reconstruct the exact doubly-spinning Myers–Perry black hole, globally smooth and CTC-free ($G_{ab}\succ 0$) on $\rho > 0$ with smooth nondegenerate $S^3$ horizon, regular axes ($c_L = c_R = 1$), and smooth corners.
   - **Class II (4-rod connected nondegenerate horizon with one finite axis rod $v_D = (n,1)$, $N = 3$):**
     - **$n = 0$ (Black Ring $S^1\times S^2$):** The 4-parameter unbalanced compatible domain is cut by our monodromy balance equation $\mathcal{R}_3^{(+)} = 1$ to the exact 3-parameter regular domain $M > 0$, $0 < 1 - \omega_1^2 < t - 1 < (1-\omega_1^2) + (1-\omega_1^2)^{-1}$ (and its $J_2 = 0$ Emparan–Reall boundary $b = \frac{2c}{1+c^2}$, $0 < \omega_1^2 < 1$), in bijection with the balanced Pomeransky–Sen'kov black ring ($\chi > 0, 0 \le \nu < \mu < 1$). The RH factorization reconstructs the globally smooth, CTC-free exterior, smooth $S^1\times S^2$ horizon, regular axes ($c_L = c_D = c_R = 1$), and smooth corners.
     - **$n \neq 0$ (Vacuum Black Lens $L(n,1)$):** Our forward prescription reproduces the exact 4-parameter unbalanced family (matching Sakamoto–Tomizawa's Chen–Teo $8\times 8$ monodromy to 50 digits on $J_2 = 0$). Testing our monodromy balance criterion $\mathcal{R}_3^{(+)} = (n+1)^2$ (and $\mathcal{R}_3^{(-)} = 4$ for the degenerate $p_D + q_D = 0$ case $n = -1$) proves analytically on both singly-spinning branches ($J_2 = 0$ and $J_2 + n J_1 = 0$) that $0 < c_D^2 < 1$ strictly on the entire compatible signature-regular domain, diagnosing the vacuum black-lens conical obstruction directly on $\mathcal{M}(w)$.
   - **Class III (General $N$-rod single-horizon spacetimes with $m \ge 1$ finite axis rods):** Necessary and sufficient algebraic compatibility and monodromy balance conditions $\mathcal{R}_m^{(\pm)} = (p_m \pm q_m)^2$, $|\det(v_a, v_{a+1})| = 1$, and signature positivity, verified explicitly on a 5-rod ($N = 4$, two finite axis rods) vacuum black hole and on the Eguchi–Hanson soliton ($c_B^2 = 1/4$).

---

## 1. Setup, Weyl–Papapetrou Coordinates, and Normalized BM Monodromy

### 1.1 Five-dimensional vacuum metric and coordinate normalizations

Consider a five-dimensional asymptotically flat, stationary, bi-axisymmetric vacuum spacetime $(\mathcal{M}_5, \mathbf{g})$ with commuting Killing vector fields $k = \partial_t$ (asymptotically timelike, unit norm at infinity) and two $2\pi$-periodic axial Killing fields $m_1 = \partial_{\tilde\phi}$, $m_2 = \partial_{\tilde\psi}$ such that at spatial infinity
$$ds_5^2 \;\simeq\; -dt^2 + dr^2 + r^2\bigl(d\theta^2 + \sin^2\theta\, d\tilde\phi^2 + \cos^2\theta\, d\tilde\psi^2\bigr), \qquad 0 \le \theta \le \tfrac{\pi}{2}, \quad \tilde\phi,\tilde\psi \sim \tilde\phi,\tilde\psi + 2\pi.$$
We carefully track two standard Weyl–Papapetrou coordinate normalizations used in the literature:

1. **Standard-basis Weyl coordinates $(\rho_{\mathrm{LT}}, z_{\mathrm{LT}})$** (Lucietti–Tomlinson `arXiv:2008.12761`): relative to $E_A = (k, m_1, m_2) = (\partial_t, \partial_{\tilde\phi}, \partial_{\tilde\psi})$,
   $$ds_5^2 \;=\; g_{AB}(\rho_{\mathrm{LT}}, z_{\mathrm{LT}})\, dx^A dx^B + e^{2\nu_{\mathrm{LT}}}(d\rho_{\mathrm{LT}}^2 + dz_{\mathrm{LT}}^2), \qquad \det g_{AB} = -\rho_{\mathrm{LT}}^2,$$
   with asymptotic identification $\rho_{\mathrm{LT}} \simeq \frac{1}{2} r^2 \sin 2\theta$, $z_{\mathrm{LT}} \simeq \frac{1}{2} r^2 \cos 2\theta$. The orbit space $\hat{\mathcal{M}} = \{(\rho_{\mathrm{LT}}, z_{\mathrm{LT}}) : \rho_{\mathrm{LT}} > 0\}$ has boundary $\rho_{\mathrm{LT}} = 0$ partitioned by $N$ turning points (corners) $z_1 < z_2 < \dots < z_N$ into $N+1$ rods $I_1 = I_L = (-\infty, z_1)$, $I_a = (z_{a-1}, z_a)$ ($a = 2,\dots,N$), and $I_{N+1} = I_R = (z_N, +\infty)$. Each axis rod $I_a \subset \hat{A}$ carries a primitive integer rod vector $v_a = v_a^1 m_1 + v_a^2 m_2 \in \mathbb{Z}^2$ ($\gcd(v_a^1, v_a^2) = 1$) degenerating on $I_a$, with $v_L = (0,1)$ and $v_R = (1,0)$; adjacent axis rods satisfy the admissibility (no-orbifold) condition $|\det(v_a, v_{a+1})| = 1$. A connected nondegenerate horizon rod $I_H = (z_{h-1}, z_h)$ carries null generator $\xi = k + \Omega_1 m_1 + \Omega_2 m_2$ and surface gravity $\kappa_H > 0$.

2. **Euler-angle Weyl coordinates $(\rho, z)$** (Sakamoto–Tomizawa `arXiv:2510.02093`): to obtain a finite asymptotic limit $M(\rho,z) \to Y_{\mathrm{flat}}$ of the coset matrix (avoiding the $O(w)$ pole at $w = \infty$ noted in `arXiv:1408.0875`), introduce Euler angles $(\phi, \psi)$ via
   $$\tilde\phi = \frac{\phi + \psi}{2}, \qquad \tilde\psi = \frac{\phi - \psi}{2} \qquad \Longleftrightarrow \qquad \partial_\phi = \frac{1}{2}(m_1 + m_2), \qquad \partial_\psi = \frac{1}{2}(m_1 - m_2),$$
   so that any primitive rod vector $v_m = p_m m_1 + q_m m_2$ and the horizon null generator $\xi = k + \Omega_1 m_1 + \Omega_2 m_2$ expand as
   $$v_m = (p_m + q_m)\,\partial_\phi + (p_m - q_m)\,\partial_\psi, \qquad \xi = \partial_t + (\Omega_1 + \Omega_2)\,\partial_\phi + (\Omega_1 - \Omega_2)\,\partial_\psi.$$
   Since the Jacobian $|\partial(\tilde\phi,\tilde\psi)/\partial(\phi,\psi)| = \frac{1}{2}$, the Killing determinant in the basis $(t, \phi, \psi)$ satisfies $\det g_{t,\phi,\psi} = \frac{1}{4}\det g_{t,\tilde\phi,\tilde\psi} = -\frac{1}{4}\rho_{\mathrm{LT}}^2 = -\rho^2$. Therefore the two Weyl charts are related by the exact scale factor $2$:
   $$\rho_{\mathrm{LT}} = 2\rho, \qquad z_{\mathrm{LT}} = 2z, \qquad w_a = \frac{z_a}{2} \quad (a = 1,\dots,N), \qquad e^{2\nu_{5D}}(\rho, z) = 4\, e^{2\nu_{\mathrm{LT}}}(2\rho, 2z). \tag{1.1}$$

### 1.2 Minimal $\mathrm{SL}(3,\mathbb{R})/\mathrm{SO}(2,1)$ coset and $\mathrm{SO}(4,4)$ embedding

Performing Kaluza–Klein reduction along $S^1(t) \to S^1(\psi) \to S^1(\phi)$ in the ansatz of `arXiv:2510.02093` (Sec. 2.1 and App. A),
$$ds_5^2 \;=\; -y^2\bigl(dt + \zeta^0(d\psi + \omega_3) + \hat{A}^0\bigr)^2 + y^{-1} e^{2U}(d\psi + \omega_3)^2 + y^{-1} e^{-2U}\bigl(e^{2\nu_{\mathrm{ST}}}(d\rho^2 + dz^2) + \rho^2 d\phi^2\bigr), \tag{1.2}$$
where $\omega_3 = \omega_{3,\phi} d\phi$, $\hat{A}^0 = \hat{A}^0_\phi d\phi$, and the 5D conformal factor is $e^{2\nu_{5D}} = y^{-1} e^{-2U} e^{2\nu_{\mathrm{ST}}}$. Dualizing $\hat{F}_2^0 = d\hat{A}^0$ and $\hat{F}_2 = d\omega_3$ on the 3D base $ds_3^2 = e^{2\nu_{\mathrm{ST}}}(d\rho^2 + dz^2) + \rho^2 d\phi^2$ via
$$-d\tilde\zeta_0 = y^3 e^{2U} \star_3 (\hat{F}_2^0 + \zeta^0 \hat{F}_2), \qquad -d\sigma = -2 e^{4U}\star_3 \hat{F}_2 + \tilde\zeta_0 d\zeta^0 - \zeta^0 d\tilde\zeta_0, \tag{1.3}$$
with orientation $\star_3(d\rho\wedge d\phi) = +\rho^{-1} dz$, $\star_3(dz\wedge d\phi) = -\rho^{-1} d\rho$, yields the 5-scalar vacuum coset matrix $M_{\mathrm{SO}(4,4)}(\rho, z) \in \mathrm{SO}(4,4)/[\mathrm{SO}(2,2)\times\mathrm{SO}(2,2)]$ of `arXiv:2510.02093` Eq. (A.14).

**Observation (Exact $\mathrm{SL}(3,\mathbb{R})$ block decoupling):** In the 8-dimensional representation of `arXiv:2510.02093` Eq. (A.14), the vacuum coset matrix $M_{\mathrm{SO}(4,4)}$ is identically block-diagonal across index subsets $\{2,6\}$, $\{1,4,7\}$, and $\{3,5,8\}$:
- Block $(2,6)$ is the $2\times 2$ identity $I_2$;
- Block $(1,4,7)$ is the unimodular $3\times 3$ $\mathrm{SL}(3,\mathbb{R})/\mathrm{SO}(2,1)$ coset matrix
  $$M_3(\rho, z) \;=\; \begin{pmatrix}
  \frac{1}{y^2} - \frac{y(\zeta^0)^2}{e^{2U}} & \frac{y\zeta^0}{e^{2U}} & \frac{y\zeta^0(\zeta^0\tilde\zeta_0 - \sigma)}{2e^{2U}} - \frac{\tilde\zeta_0}{y^2} \\[4pt]
  -\frac{y\zeta^0}{e^{2U}} & \frac{y}{e^{2U}} & -\frac{y(\sigma - \zeta^0\tilde\zeta_0)}{2e^{2U}} \\[4pt]
  \frac{y\zeta^0(\zeta^0\tilde\zeta_0 - \sigma)}{2e^{2U}} - \frac{\tilde\zeta_0}{y^2} & \frac{y(\sigma - \zeta^0\tilde\zeta_0)}{2e^{2U}} & y e^{2U} + \frac{\tilde\zeta_0^2}{y^2} - \frac{y(\sigma - \zeta^0\tilde\zeta_0)^2}{4e^{2U}}
  \end{pmatrix}, \tag{1.4}$$
  satisfying $\det M_3 = 1$ and $M_3^\sharp := \eta_3 M_3^T \eta_3 = M_3$ with $\eta_3 = \mathrm{diag}(-1, 1, -1)$ (so $S_3 := \eta_3 M_3$ is symmetric with $\det S_3 = +1$);
- Block $(3,5,8)$ is uniquely determined by the $\mathrm{SO}(4,4)$ orthogonality condition $M^{-1} = \eta_8 M^T \eta_8$ ($\eta_8 = \begin{pmatrix}0&I_4\\I_4&0\end{pmatrix}$), which pairs indices $(1,4,7) \leftrightarrow (5,8,3)$ and hence forces
  $$M_{(3,5,8)}(\rho, z) \;=\; P\,\bigl(M_3(\rho, z)^{-1}\bigr)^T P^T, \qquad P \;=\; \begin{pmatrix} 0 & 0 & 1 \\ 1 & 0 & 0 \\ 0 & 1 & 0 \end{pmatrix}. \tag{1.5}$$

Furthermore, writing the $(t, \psi)$ $2\times 2$ Killing metric block as $\mathcal{H} = \begin{pmatrix} g_{tt} & g_{t\psi} \\ g_{t\psi} & g_{\psi\psi} \end{pmatrix}$ and $\mathbf{A}_\phi = \begin{pmatrix} A_t \\ \omega_{3,\phi} \end{pmatrix} = \mathcal{H}^{-1}\begin{pmatrix} g_{t\phi} \\ g_{\psi\phi} \end{pmatrix}$ (where $A_t = \hat{A}^0_\phi + \zeta^0\omega_{3,\phi}$), direct algebraic expansion of (1.4) yields the **ergosurface-smooth Schur factorization** (verified symbolically in `verify_all.py`, Block 1A):
$$S_3(\rho, z) = \eta_3 M_3(\rho, z) = \begin{pmatrix} I_2 & 0 \\ \Phi^T & 1 \end{pmatrix}\begin{pmatrix} \mathcal{H}^{-1} & 0 \\ 0 & \det\mathcal{H} \end{pmatrix}\begin{pmatrix} I_2 & \Phi \\ 0 & 1 \end{pmatrix}, \tag{1.6}$$
where $\Delta := m_{00}m_{11} + m_{01}^2 = (y e^{2U})^{-1} = -(\det\mathcal{H})^{-1}$,
$$\mathcal{H} = \frac{1}{\Delta}\begin{pmatrix} -m_{11} & -m_{01} \\ -m_{01} & m_{00} \end{pmatrix}, \qquad \Phi = \mathcal{H}\, S_{3,\mathrm{ur}} = \begin{pmatrix} -\tilde\zeta_0 \\ \frac{1}{2}(\sigma + \zeta^0\tilde\zeta_0) \end{pmatrix}, \qquad e^{2\nu_{5D}} = \Delta\, e^{2\nu_{\mathrm{ST}}} = \frac{e^{2\nu_{\mathrm{ST}}}}{-\det\mathcal{H}}, \tag{1.7}$$
and the Hodge duality equations (1.3) take the manifestly $\mathrm{SL}(2,\mathbb{R})$-covariant, ergosurface-smooth ($g_{tt}=0$-regular) form
$$\partial_\rho \mathbf{A}_\phi = +\frac{\rho}{\det\mathcal{H}}\,\mathcal{H}^{-1}\partial_z \Phi, \qquad \partial_z \mathbf{A}_\phi = -\frac{\rho}{\det\mathcal{H}}\,\mathcal{H}^{-1}\partial_\rho \Phi. \tag{1.8}$$
The 5D vacuum Einstein equations are completely equivalent to the 2D $\mathrm{SL}(3,\mathbb{R})/\mathrm{SO}(2,1)$ sigma-model and Virasoro equations
$$\partial_\rho(\rho\,\partial_\rho M_3 M_3^{-1}) + \partial_z(\rho\,\partial_z M_3 M_3^{-1}) = 0, \tag{1.9}$$
$$\partial_\rho \ln e^{2\nu_{\mathrm{ST}}} = \frac{\rho}{4}\operatorname{Tr}\!\bigl[(\partial_\rho M_3 M_3^{-1})^2 - (\partial_z M_3 M_3^{-1})^2\bigr], \qquad \partial_z \ln e^{2\nu_{\mathrm{ST}}} = \frac{\rho}{2}\operatorname{Tr}\!\bigl[(\partial_\rho M_3 M_3^{-1})(\partial_z M_3 M_3^{-1})\bigr]. \tag{1.10}$$

### 1.3 Normalized Breitenlohner–Maison monodromy and ADM asymptotics

By the Breitenlohner–Maison axis-limit theorem (`arXiv:1408.0875` Sec. 3; `arXiv:2510.02093` Eq. (2.11)), the normalized monodromy matrix $\mathcal{M}_3(w)$ is obtained by evaluating $M_3(\rho, z)$ on the left semi-infinite axis $I_L = (-\infty, w_1)$ and analytically continuing $z \mapsto w \in \mathbb{C}$:
$$\mathcal{M}_3(w) \;=\; \lim_{\rho \to 0^+,\, z = w < w_1} M_3(\rho, z). \tag{1.11}$$
As $w \to \infty$, asymptotic flatness (`arXiv:2510.02093` Sec. 2.3 and App. A) forces the normalization
$$\mathcal{M}_3(w) \;=\; Y_3 + \frac{Y_3 Q_3}{w} + O(w^{-2}), \qquad Y_3 = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 0 & -1 \\ 0 & 1 & 0 \end{pmatrix}, \qquad Y_3 Q_3 = \begin{pmatrix} -\frac{2M}{3\pi} & 0 & \frac{J_1 - J_2}{2\pi} \\ 0 & -1 & -\frac{M}{3\pi} \\ \frac{J_1 - J_2}{2\pi} & \frac{M}{3\pi} & q_{77} \end{pmatrix}, \tag{1.12}$$
where $(M, J_1, J_2)$ are the ADM mass and two angular momenta, the $(2,2)$ entry $-1$ fixes the unit $S^3_\infty$ orbifold charge (no ALE deficit at infinity), and $q_{77}$ is the subleading dipole/twist moment.

---

## 2. Forward Prescription for Monodromy Pole Residues (Theorems 1 and 2)

### 2.1 Boundary transfer matrix $F_L(k)$ from rod data

Recall from Lucietti–Tomlinson (`arXiv:2008.12761`, Sec. 3.3–3.4 and Sec. 5) how the Belinsky–Zakharov spectral equations integrated along the boundary $\rho_{\mathrm{LT}} = 0$ encode the metric and Ernst/twist potentials on every rod $I_a$ ($a = 1,\dots,N+1$). For each rod $I_a$, let $L_a \in \mathrm{GL}(3,\mathbb{R})$ ($\det L_a = \pm 1$) transform the adapted Killing basis $\tilde{E}_A$ to the standard basis $E_A = (k, m_1, m_2)$ via $\tilde{E}_A = (L_a^{-1})_A{}^B E_B$:
- On an axis rod $I_a$ with primitive rod vector $v_a = (v_a^1, v_a^2)$ and complementary generator $u_a = (u_a^1, u_a^2)$ ($\epsilon_a^{-1} := u_a^1 v_a^2 - u_a^2 v_a^1 = \pm 1$), $\tilde{E}_A = (k, u_a, v_a)$ and $L_a = \mathrm{diag}(1, A_a^{-1})$ with $A_a = \begin{pmatrix} u_a^1 & u_a^2 \\ v_a^1 & v_a^2 \end{pmatrix}$. In particular, $L_L = I_3$ and $L_R = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 0 & 1 \\ 0 & 1 & 0 \end{pmatrix}$.
- On a horizon rod $I_h$ with angular velocities $(\Omega_1^h, \Omega_2^h)$, $\tilde{E}_A = (m_1, m_2, \xi_h)$ and $L_h = \begin{pmatrix} -\Omega_1^h & -\Omega_2^h & 1 \\ 1 & 0 & 0 \\ 0 & 1 & 0 \end{pmatrix}$.

Define the boundary spectral matrices ($k \in \mathbb{C}$, $z \in I_a$)
$$X_a(z, k) \;=\; L_a \begin{pmatrix} -1 & 0 & \beta_0^a(z) \\ 0 & -1 & \beta_1^a(z) \\ 0 & 0 & 2(k - z) \end{pmatrix} L_a^{-1}, \tag{2.1}$$
where $\beta_\mu^a(z) = b_\mu^a(z)$ are the axis Ernst potentials (gauged to vanish at $z_{a-1}$ for finite rods $a=2,\dots,N$, and at $\pm\infty$ on $I_L, I_R$) and $\beta_i^h(z) = \chi_i^h(z) = \chi_i(z) - \chi_i(z_{h-1})$ are the horizon twist potentials (with $\chi_i^h(z_h) = \frac{4}{\pi} J_i^h$). Defining $P_a(k) = X_a(z_a, k)^{-1} X_{a+1}(z_a, k)$, $Q_a(k) = P_a(k)\cdots P_N(k)$, and $C = \mathrm{diag}(-1, 1, -1)$, the boundary transfer matrices are
$$F_a(k) \;=\; -P_{a-1}(k)^{-1}\cdots P_1(k)^{-1} C^{-1} P_N(k)^T \cdots P_a(k)^T, \qquad F_L(k) = -C^{-1} Q_1(k)^T, \qquad F_R(k) = -Q_1(k)^{-1} C^{-1}. \tag{2.2}$$
Every $F_a(k)$ satisfies $\det F_a(k) \equiv -1$, and the **moduli space equations** are simply the symmetry condition
$$F_L(k)^T \;=\; F_L(k) \qquad \forall k \in \mathbb{C} \tag{2.3}$$
(which automatically forces $F_a(k)^T = F_a(k)$ for all $a$). Equivalently, $Q_1(k)$ factors as
$$Q_1(k) = X_L(z_1, k)^{-1} R_2(k)\cdots R_N(k) X_R(z_N, k), \qquad R_a(k) = I_3 + \frac{S_a}{k - z_a}, \qquad R_a(k)^{-1} = I_3 - \frac{S_a}{k - z_{a-1}}, \tag{2.4}$$
with rank-1 nilpotent-plus-projection matrices
$$S_a \;=\; L_a \begin{pmatrix} 0 & 0 & -\tfrac{1}{2}\beta_0^a(z_a) \\ 0 & 0 & -\tfrac{1}{2}\beta_1^a(z_a) \\ 0 & 0 & \ell_a \end{pmatrix} L_a^{-1} \qquad (\ell_a = z_a - z_{a-1} = 2(w_a - w_{a-1}) > 0). \tag{2.5}$$
On $I_L$, writing $h^L_{\mu\nu}(z)$ for the $(t, m_1)$ metric block ($h^L := \det h^L_{\mu\nu} < 0$) and $b^L = (b^L_0, b^L_1)^T$, Theorem 1 of `arXiv:2008.12761` states $h^L_{\mu\nu} = -F_{L,\mu\nu} + F_{L,22}^{-1} F_{L,\mu 2} F_{L,2\nu}$, $b^L_\mu = F_{L,\mu 2}/F_{L,22}$, and $h^L = -F_{L,22}^{-1}$. Block-factoring $F_L(z)$ and inverting immediately gives
$$F_L(z) = \begin{pmatrix} I_2 & b^L \\ 0 & 1 \end{pmatrix}\begin{pmatrix} -h^L & 0 \\ 0 & -(h^L)^{-1} \end{pmatrix}\begin{pmatrix} I_2 & 0 \\ (b^L)^T & 1 \end{pmatrix}, \qquad -F_L(z)^{-1} = \begin{pmatrix} I_2 & 0 \\ -(b^L)^T & 1 \end{pmatrix}\begin{pmatrix} (h^L)^{-1} & 0 \\ 0 & h^L \end{pmatrix}\begin{pmatrix} I_2 & -b^L \\ 0 & 1 \end{pmatrix}. \tag{2.6}$$

### 2.2 Theorem 1 (Master Algebraic Bridge)

**Theorem 1.** *Let $(\mathcal{M}_5, \mathbf{g})$ be any asymptotically flat, stationary, bi-axisymmetric 5D vacuum spacetime with boundary transfer matrix $F_L(k)$ satisfying (2.3) and $S := \sum_{a=2}^N S_a$. Then the normalized $\mathrm{SL}(3,\mathbb{R})/\mathrm{SO}(2,1)$ Breitenlohner–Maison monodromy matrix $\mathcal{M}_3(w)$ in the Euler-angle reduction $(\phi,\psi) = (\tilde\phi+\tilde\psi,\tilde\phi-\tilde\psi)$ satisfies the exact global identity on $\mathbb{CP}^1$:*
$$\eta_3\,\mathcal{M}_3(w) \;=\; G(w)^T \bigl(-F_L(2w)^{-1}\bigr) G(w), \qquad \mathcal{M}_3(w)^{-1}\eta_3 \;=\; G(w)^{-1}\bigl(-F_L(2w)\bigr) G(w)^{-T}, \tag{2.7}$$
*where $G(w)$ is the unimodular ($\det G(w) \equiv -1$) linear matrix*
$$G(w) \;=\; \begin{pmatrix} 1 & 0 & 0 \\ 0 & 2 & 2(w + c_0) \\ 0 & 0 & -\tfrac{1}{2} \end{pmatrix}, \qquad G(w)^{-1} \;=\; \begin{pmatrix} 1 & 0 & 0 \\ 0 & \tfrac{1}{2} & 2(w + c_0) \\ 0 & 0 & -2 \end{pmatrix}, \qquad c_0 \;=\; \frac{S_0{}^0 + 2 S_1{}^1 - 2 z_N}{4}. \tag{2.8}$$
*Conversely, given $\mathcal{M}_3(w)^{-1}\eta_3 = Y_{\mathrm{sym}} + T^{(1)} w^{-1} + T^{(2)} w^{-2} + O(w^{-3})$ ($Y_{\mathrm{sym}} = \eta_3 Y_3 = \mathrm{diag}(-1, \begin{pmatrix}0&-1\\-1&0\end{pmatrix})$), the constant $c_0$ is uniquely recovered from the monodromy residues via*
$$c_0 \;=\; -T^{(1)}_{12} - T^{(2)}_{22}. \tag{2.9}$$
*Moreover, under the $\mathbb{Z}_2$ reflection $\tilde\psi \mapsto -\tilde\psi$ (dual Euler reduction $(\phi',\psi') = (\tilde\phi-\tilde\psi, \tilde\phi+\tilde\psi)$), the dual normalized monodromy $\mathcal{M}_3^{(-)}(w)$ is given by (2.7) with $F_L(2w)$ replaced by $J_- F_L(2w) J_-$, where $J_- = \mathrm{diag}(1,1,-1)$.*

**Proof.** We evaluate $M_3(\rho, z)$ in (1.4) as $\rho \to 0^+$ along $I_L = (-\infty, w_1)$, where $z_{\mathrm{LT}} = 2z$, $\rho_{\mathrm{LT}} = 2\rho$, and $m_2 = \partial_{\tilde\psi}$ degenerates. By `arXiv:2008.12761` Eq. (2.11) and (2.29), near $I_L$ the Killing metric in $(t, \tilde\phi, \tilde\psi)$ expands as
$$g_{t\tilde\psi} = 4\rho^2 (h^L)^{-1} w_0^{\mathrm{LT}} + O(\rho^4), \quad g_{\tilde\phi\tilde\psi} = 4\rho^2 (h^L)^{-1} w_1^{\mathrm{LT}} + O(\rho^4), \quad g_{\tilde\psi\tilde\psi} = -4\rho^2 (h^L)^{-1} + O(\rho^4),$$
with $2 w_\mu^{\mathrm{LT}} = \partial_{z_{\mathrm{LT}}} b^L_\mu = \frac{1}{2}\partial_z b^L_\mu$. Evaluating the $(t,\psi)$ metric block $\mathcal{H}$ at $\rho = 0$ on $I_L$ gives $g_{tt} = h^L_{00}$, $g_{t\psi} = \frac{1}{2} h^L_{01}$, $g_{\psi\psi} = \frac{1}{4} h^L_{11}$, hence $\det\mathcal{H} = \frac{1}{4} h^L$ and
$$\mathcal{H}^{-1} \;=\; \frac{4}{h^L}\begin{pmatrix} \frac{1}{4} h^L_{11} & -\frac{1}{2} h^L_{01} \\ -\frac{1}{2} h^L_{01} & h^L_{00} \end{pmatrix} \;=\; \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix} (h^L)^{-1} \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix}.$$
Next, substituting the $O(\rho^2)$ expansions of $g_{\cdot\tilde\psi}$ into the Kaluza–Klein 1-forms $\hat{A}^0_\phi$ and $\omega_{3,\phi}$ (`arXiv:2510.02093` Eq. (A.6)) yields
$$\hat{A}^0_\phi + \zeta^0(\omega_{3,\phi} - 1) \;=\; \frac{4\rho^2\, w_0^{\mathrm{LT}}}{h^L h^L_{00}} + O(\rho^4), \qquad \omega_{3,\phi} - 1 \;=\; -\frac{8\rho^2}{(h^L)^2}\bigl(h^L_{01} w_0^{\mathrm{LT}} - h^L_{00} w_1^{\mathrm{LT}} - h^L_{00}\bigr) + O(\rho^4).$$
Plugging these into the Hodge duality equations (1.3) at $\rho \to 0^+$ (using $y^3 e^{2U} = \frac{1}{4} h^L h^L_{00}$ and $e^{4U} = -\frac{(h^L)^2}{16 h^L_{00}}$):
1. $-\partial_z \tilde\zeta_0 = y^3 e^{2U} \rho^{-1}\partial_\rho(\hat{A}^0_\phi + \zeta^0 \omega_{3,\phi}) = 2 w_0^{\mathrm{LT}} = \frac{1}{2}\partial_z b^L_0$. Matching the $z \to -\infty$ boundary condition $\tilde\zeta_0, b^L_0 \to 0$ gives the exact axis identity
   $$\tilde\zeta_0(0, z) \;=\; -\frac{1}{2}\, b^L_0(2z).$$
2. For $\Phi_\psi := \frac{1}{2}(\sigma + \zeta^0 \tilde\zeta_0)$, using (1.3) gives
   $$\partial_z(\sigma + \zeta^0 \tilde\zeta_0) = 2 e^{4U}\rho^{-1}\partial_\rho \omega_{3,\phi} + 2\zeta^0 \partial_z\tilde\zeta_0 = \left(2\frac{h^L_{01}}{h^L_{00}} w_0^{\mathrm{LT}} - 2 w_1^{\mathrm{LT}} - 2\right) - \frac{h^L_{01}}{h^L_{00}}(2 w_0^{\mathrm{LT}}) = -2 - \frac{1}{2}\partial_z b^L_1(2z).$$
   Remarkably, the $h^L_{01} w_0^{\mathrm{LT}}$ terms cancel identically! Integrating along $I_L$ gives $\Phi_\psi(0, z) = -(z + c_0) - \frac{1}{4} b^L_1(2z)$ for an integration constant $c_0 \in \mathbb{R}$.

Substituting $\mathcal{H}^{-1}$, $\det\mathcal{H} = \frac{1}{4}h^L$, and $\Phi = \bigl(\frac{1}{2} b^L_0,\; -(z+c_0) - \frac{1}{4} b^L_1\bigr)^T$ into the Schur factorization (1.6) and comparing with (2.6) gives immediately
$$S_3(0, z) = \begin{pmatrix} I_2 & 0 \\ \Phi^T & 1 \end{pmatrix}\begin{pmatrix} D_2 (h^L)^{-1} D_2 & 0 \\ 0 & \frac{1}{4} h^L \end{pmatrix}\begin{pmatrix} I_2 & \Phi \\ 0 & 1 \end{pmatrix} = G(z)^T \bigl(-F_L(2z)^{-1}\bigr) G(z),$$
with $D_2 = \mathrm{diag}(1, 2)$ and $G(z)$ as in (2.8) (check: $D_2^{-1}([0, 2(z+c_0)]^T + \frac{1}{2} b^L)$ has components $(\frac{1}{2} b^L_0, (z+c_0) + \frac{1}{4} b^L_1)$; flipping the sign of column 3 of $G$ via $-\frac{1}{2}$ matches the $(1,2)$ sign of $Y_{\mathrm{sym}}$). By analytic continuation $z \mapsto w \in \mathbb{C}$, (2.7) holds globally on $\mathbb{CP}^1$.

To fix $c_0$, expand $h^L_{\mu\nu}(2w)$ as $w \to \infty$ using `arXiv:2008.12761` Eq. (5.13): $h^L_{00} = -1 - \frac{S_0{}^0}{2w} + O(w^{-2})$, $h^L_{11} = -4w + 2(z_N - S_1{}^1) + O(w^{-1})$, $h^L_{01} = O(w^{-1})$, $b^L_\mu = O(w^{-1})$. Then $h^L = 4w + 2(S_0{}^0 - z_N + S_1{}^1) + O(w^{-1})$ and $4(h^L)^{-1}_{11} = -w^{-1} - \frac{z_N - S_1{}^1}{2 w^2} + O(w^{-3})$. Therefore the $(2,2)$ entry of $G(w)^T(-F_L(2w)^{-1})G(w)$ expands as
$$S_{3,22}(w) = 4(w + c_0)^2 (h^L)^{-1}_{11} + \frac{1}{4} h^L + O(w^{-1}) = \left(-2c_0 + \frac{S_0{}^0 + 2 S_1{}^1 - 2 z_N}{2}\right) + O(w^{-1}).$$
The asymptotic flatness normalization $S_3(\infty) = Y_{\mathrm{sym}}$ requires $S_{3,22}(\infty) = 0$, which fixes $c_0 = \frac{1}{4}(S_0{}^0 + 2S_1{}^1 - 2z_N)$ uniquely. Conversely, from $-F_L(2w) = G(w) S_3(w)^{-1} G(w)^T$, the $(1,2)$ entry is $-F_{L,12}(2w) = -(S_3^{-1})_{12}(w) - (w+c_0)(S_3^{-1})_{22}(w)$. Since $F_{L,12}(2w) = F_{L,22} b^L_1 = O(w^{-2})$ and $(S_3^{-1})_{12} = -1 + T^{(1)}_{12} w^{-1} + O(w^{-2})$, $(S_3^{-1})_{22} = w^{-1} + T^{(2)}_{22} w^{-2} + O(w^{-3})$, the $O(1)$ term cancels identically and the $O(w^{-1})$ coefficient vanishes iff $-T^{(1)}_{12} - c_0 - T^{(2)}_{22} = 0$, proving (2.9). Finally, under $\tilde\psi \mapsto -\tilde\psi$, the $(t, \tilde\phi)$ metric block $h^L_{\mu\nu}$ is unchanged while the 5D orientation flips sign, so $b^L_\mu \mapsto -b^L_\mu$; by (2.6) this conjugates $F_L \mapsto J_- F_L J_-$. $\blacksquare$

### 2.3 Theorem 2 (Closed-Form Forward Residue Prescription and $\mathrm{SO}(4,4)$ Uplift)

**Theorem 2 (Forward Prescription).** *Given admissible rod data $\{w_1 < \dots < w_N;\, v_a\}$ ($z_a = 2w_a$) and compatible ADM charges $(M, J_1, J_2)$ solving the boundary moduli equations $F_L(k)^T = F_L(k)$ (2.3) (producing the finite set of moduli $\{b^L_\mu(z_1), b^R_\mu(z_N), b^a_\mu(z_a), \Omega_i^h, \chi_i^h(z_h)\}$), the normalized Breitenlohner–Maison monodromy matrix $\mathcal{M}_3(w)$ and its inverse $\mathcal{M}_3(w)^{-1}$ are purely rational functions with ONLY simple poles at the $N$ rod corners $w_j = z_j/2$:*
$$\mathcal{M}_3(w) \;=\; Y_3 + \sum_{j=1}^{N} \frac{A_j^{(3)}}{w - w_j}, \qquad \mathcal{M}_3(w)^{-1} \;=\; Y_3^{-1} - \sum_{j=1}^{N} \frac{B_j^{(3)}}{w - w_j}, \tag{2.10}$$
*whose residue matrices are given in closed algebraic form by*
$$A_j^{(3)} \;=\; \frac{1}{2}\,\eta_3\, G(w_j)^T \,\mathrm{Res}_{k=z_j}\!\bigl(-F_L(k)^{-1}\bigr)\, G(w_j), \qquad B_j^{(3)} \;=\; \frac{1}{2}\, G(w_j)^{-1}\,\mathrm{Res}_{k=z_j}\!\bigl(F_L(k)\bigr)\, G(w_j)^{-T}\,\eta_3, \tag{2.11}$$
*where, setting $\mathcal{U}_L = \mathrm{Res}_{k=z_1} X_L(z_1,k)^{-1} = \frac{1}{2}\begin{pmatrix}0&0&b^L_0(z_1)\\0&0&b^L_1(z_1)\\0&0&1\end{pmatrix}$ and $\mathcal{U}_R = \mathrm{Res}_{k=z_N} X_R(z_N,k)^{-1} = \frac{1}{2} L_R \begin{pmatrix}0&0&b^R_0(z_N)\\0&0&b^R_1(z_N)\\0&0&1\end{pmatrix} L_R^{-1}$, the transfer residues are the explicit single-pole products*
$$\mathrm{Res}_{k=z_j}\!\bigl(-F_L(k)^{-1}\bigr) = \begin{cases}
-C\, X_R(z_N, z_j)^{-1} \left(\prod_{m=N}^{j+2} R_m(z_j)^{-1}\right) S_{j+1} \left(\prod_{m=j}^{2} R_m(z_j)^{-1}\right) X_L(z_1, z_j), & 1 \le j \le N-1, \\[6pt]
+C\,\mathcal{U}_R \left(\prod_{m=N}^{2} R_m(z_N)^{-1}\right) X_L(z_1, z_N), & j = N,
\end{cases} \tag{2.12}$$
$$\mathrm{Res}_{k=z_j}\!\bigl(F_L(k)\bigr) = \begin{cases}
-C^{-1}\left[\mathcal{U}_L \left(\prod_{m=2}^{N} R_m(z_1)\right) X_R(z_N, z_1)\right]^T, & j = 1, \\[6pt]
-C^{-1}\left[X_L(z_1, z_j)^{-1}\left(\prod_{m=2}^{j-1} R_m(z_j)\right) S_j \left(\prod_{m=j+1}^{N} R_m(z_j)\right) X_R(z_N, z_j)\right]^T, & 2 \le j \le N.
\end{cases} \tag{2.13}$$
*These residues automatically satisfy ALL algebraic coset and factorization constraints:*
1. *(Rank-1 and $\sharp$-symmetry)* $\operatorname{rank}(A_j^{(3)}) = \operatorname{rank}(B_j^{(3)}) = 1$ and $(A_j^{(3)})^\sharp = A_j^{(3)}$, $(B_j^{(3)})^\sharp = B_j^{(3)}$, so $A_j^{(3)} = \alpha_j a_j a_j^T \eta_3$ and $B_j^{(3)} = \beta_j \eta_3 b_j b_j^T$;
2. *(Unit determinant & orthogonality)* $\det\mathcal{M}_3(w) \equiv 1$ identically on $\mathbb{C}$ (all $O((w-w_j)^{-3})$, $O((w-w_j)^{-2})$, $O((w-w_j)^{-1})$ determinant poles vanish automatically), $A_j^{(3)} B_j^{(3)} = 0 \iff a_j^T b_j = 0$, and $\mathcal{M}_{\mathrm{reg}}(w_j)\eta_3 b_j = \tilde{\gamma}_j \alpha_j a_j$ for a unique constant $\tilde{\gamma}_j \in \mathbb{R}$;
3. *(Exact ADM charges)* $Y_3^{-1}\sum_{j=1}^N A_j^{(3)} = Q_3$ matches (1.12) with the exact ADM mass $M$ and angular momentum difference $J_1 - J_2$ (and $J_1 + J_2$ in the dual monodromy $\mathcal{M}_3^{(-)}(w)$);
4. *(Canonical $\mathrm{SO}(4,4)$ uplift)* The $8\times 8$ $\mathrm{SO}(4,4)$ monodromy matrix $\mathcal{M}_{\mathrm{SO}(4,4)}(w) = Y_{\mathrm{flat}} + \sum_{j=1}^N \frac{A_j^{(8)}}{w - w_j}$ of `arXiv:2510.02093` is given by placing $A_j^{(3)}$ in block $(1,4,7)$, $-P B_j^{(3)T} P^T$ in block $(3,5,8)$, and $0$ in $(2,6)$, automatically yielding $\operatorname{rank}(A_j^{(8)}) = 2$ and $\Gamma^{(a)} = \Gamma^{(b)} = 0_{N\times N}$.

**Proof.** From (2.2) and $F_L^T = F_L$, we have $F_L(k) = -C^{-1} Q_1(k)^T$ and $-F_L(k)^{-1} = C Q_1(k)^{-1}$ (since $C = C^{-1} = C^T$ and $Q_1^T = C Q_1 C$). By (2.4), $Q_1(k)$ and $Q_1(k)^{-1}$ are ordered products of factors each having at most a single simple pole at one of the $N$ distinct corners $z_1 < \dots < z_N$: in $Q_1(k)^{-1} = X_R(z_N,k)^{-1} R_N(k)^{-1}\cdots R_2(k)^{-1} X_L(z_1,k)$, the pole at $z_j$ ($1 \le j \le N-1$) occurs solely in $R_{j+1}(k)^{-1} = I_3 - S_{j+1}/(k-z_j)$, and the pole at $z_N$ occurs solely in $X_R(z_N, k)^{-1}$; in $Q_1(k)$, the pole at $z_1$ occurs solely in $X_L(z_1,k)^{-1}$ and the pole at $z_j$ ($2 \le j \le N$) occurs solely in $R_j(k) = I_3 + S_j/(k-z_j)$. This proves (2.12)–(2.13) and shows that every transfer residue has rank $\le 1$ (exact rank $1$ since $S_a, \mathcal{U}_L, \mathcal{U}_R$ each have rank $1$ and all remaining factors evaluated at $z_j$ are invertible for distinct $z_1 < \dots < z_N$).

Because $G(w)$ and $G(w)^{-1}$ are polynomials in $w$, substituting $k = 2w$ (giving the Jacobian factor $\frac{1}{2}$ in residues) into Theorem 1 shows that $\mathcal{M}_3(w)$ and $\mathcal{M}_3(w)^{-1}$ are meromorphic on $\mathbb{CP}^1$ with ONLY simple poles at $w_1,\dots,w_N$ and finite limits $Y_3, Y_3^{-1}$ at $w = \infty$. By Liouville's theorem, (2.10)–(2.11) hold identically. Properties (1)–(2) follow immediately from $S_3(w) S_3(w)^{-1} \equiv I_3$, $S_3^T = S_3$, and $\det S_3(w) = (\det G)^2 \det(-F_L^{-1}) \equiv 1$: expanding $\mathcal{M}_3(w)\mathcal{M}_3(w)^{-1} = I_3$ around $w = w_j$ gives at $O((w-w_j)^{-2})$ that $-A_j^{(3)} B_j^{(3)} = 0 \implies a_j^T b_j = 0$, and at $O((w-w_j)^{-1})$ that $A_j^{(3)} \mathcal{M}_{\mathrm{reg}}^{-1}(w_j) = \mathcal{M}_{\mathrm{reg}}(w_j) B_j^{(3)}$, whose rank-1 right-multiplication by $b_j$ yields $\mathcal{M}_{\mathrm{reg}}(w_j)\eta_3 b_j = \tilde{\gamma}_j \alpha_j a_j$. Property (3) follows directly from the $O(w^{-1})$ asymptotics in the proof of Theorem 1 and `arXiv:2008.12761` Eq. (5.16)–(5.18). Property (4) follows from (1.5): $M_{(3,5,8)}(w) = P (M_3(w)^{-1})^T P^T = P Y_3^{-T} P^T - \sum_j \frac{P B_j^{(3)T} P^T}{w-w_j}$, and the block decoupling of $a_j$ (in $(3,5,8)$) and $\eta_8 b_j$ (in $(1,4,7)$) implies $a_k^T \eta_8 a_l = 0$ and $b_k^T \eta_8 b_l = 0$ for all $k, l$, hence $\Gamma^{(a)} = \Gamma^{(b)} = 0$. $\blacksquare$

---

## 3. Monodromy Principal-Minor Theorem for Conical Balance (Theorem 3)

We now show how the conical excess/deficit $c_m$ on every finite axis rod $I_m = (w_{m-1}, w_m)$ and the surface gravity $\kappa_h$ on every nondegenerate horizon rod $I_h = (w_{h-1}, w_h)$ are read off **purely algebraically from the monodromy matrix $\mathcal{M}_3(w)$**, without solving the bulk 2D PDEs.

### 3.1 Algebraic Riemann–Hilbert factorization and conformal factor

Following Katsimpouri–Kleinschmidt–Virmani (`arXiv:1211.3044`) and Chakrabarty–Virmani (`arXiv:1408.0875` Sec. 4.1), for a simple-pole rank-1 monodromy $\mathcal{M}_3(w) = Y_3 + \sum_{k=1}^N \frac{\alpha_k a_k a_k^T \eta_3}{w - w_k}$ with inverse $\mathcal{M}_3(w)^{-1} = Y_3^{-1} - \sum_{k=1}^N \frac{\beta_k \eta_3 b_k b_k^T}{w - w_k}$, introduce the coordinate-dependent spectral pole trajectories on $\rho > 0$:
$$t_k(\rho, z) \;=\; \frac{(z - w_k) + \sqrt{(z - w_k)^2 + \rho^2}}{\rho} \;>\; 0, \qquad \nu_k(\rho, z) \;=\; -\frac{2 t_k}{\rho(1 + t_k^2)} \;=\; -\frac{1}{\sqrt{(z - w_k)^2 + \rho^2}} \;<\; 0. \tag{3.1}$$
Because $a_k^T b_k = 0$, the regularized matrix $\mathcal{A}_k = \bigl[\mathcal{M}_3(t,x) - \frac{\nu_k A_k^{(3)}}{1 + t t_k}\bigr]_{t = -1/t_k}$ satisfies $\mathcal{A}_k \eta_3 b_k = \mathcal{M}_{\mathrm{reg}}(w_k)\eta_3 b_k = \tilde{\gamma}_k \alpha_k a_k$, so the Katsimpouri–Kleinschmidt–Virmani diagonal parameter is $\gamma_k(\rho, z) = \tilde{\gamma}_k / \nu_k(\rho, z)$ where $\tilde{\gamma}_k$ is a **spacetime-independent monodromy constant**. Thus the $N\times N$ factorization matrix $\Gamma(\rho, z)$ has entries
$$\Gamma_{kl}(\rho, z) \;=\; \begin{cases} \dfrac{\tilde{\gamma}_k}{t_k(\rho, z)\,\nu_k(\rho, z)} & (k = l), \\[8pt] \dfrac{a_k^T b_l}{t_k(\rho, z) - t_l(\rho, z)} & (k \neq l), \end{cases} \tag{3.2}$$
and the canonical Riemann–Hilbert factorization $\mathcal{M}_3(w) = A_-^\sharp(t) M_3(\rho, z) A_+(t)$ yields (`arXiv:1408.0875` Eq. (4.17); `arXiv:1211.3044` Eq. (4.19)):
$$M_3(\rho, z) \;=\; Y_3 + Y_3 \sum_{k,l=1}^{N} t_k^{-1}\,\eta_3 b_k\, (\Gamma^{-1})_{kl}\, a_l^T \eta_3, \qquad e^{2\nu_{\mathrm{ST}}}(\rho, z) \;=\; k_{\mathrm{BM}} \prod_{j=1}^{N} \bigl(t_j \nu_j\bigr)\, \det\Gamma(\rho, z). \tag{3.3}$$

### 3.2 Theorem 3 (Monodromy Principal-Minor Theorem)

Define the constant $N\times N$ **monodromy Gram matrix** $\mathbf{K}$ purely from the monodromy data $\{w_k, a_k, b_k, \tilde{\gamma}_k\}$:
$$\mathbf{K}_{kl} \;:=\; \begin{cases} -\tilde{\gamma}_k & (k = l), \\[6pt] \dfrac{a_k^T b_l}{w_l - w_k} & (k \neq l), \end{cases} \qquad 1 \le k, l \le N, \tag{3.4}$$
and for each rod $I_m = (w_{m-1}, w_m)$ ($m = 1,\dots,N+1$, with $w_0 = -\infty, w_{N+1} = +\infty$), define the **principal-minor ratio**
$$\mathcal{R}_m \;:=\; \frac{\det\!\bigl(\mathbf{K}_{[1..m-1]}\bigr)\,\det\!\bigl(\mathbf{K}_{[m..N]}\bigr)}{\det(\mathbf{K})}, \tag{3.5}$$
with the convention $\det(\mathbf{K}_\emptyset) = 1$. Let $\mathcal{R}_m^{(+)}$ and $\mathcal{R}_m^{(-)}$ denote this invariant evaluated on $\mathcal{M}_3(w)$ and on the dual Euler monodromy $\mathcal{M}_3^{(-)}(w)$, respectively.

**Theorem 3.** *Assume $\det(\mathbf{K}) \neq 0$ (automatic for every asymptotically flat 5D vacuum black hole since $e^{2\nu_{\mathrm{ST}}} \to 1$ at infinity). Then:*
1. *(Gauge invariance)* $\mathcal{R}_m$ is strictly invariant under arbitrary nonzero rescalings $a_k \mapsto r_k a_k$, $b_k \mapsto s_k b_k$ of the rank-1 residue factors, hence depends canonically only on $\mathcal{M}_3(w)$.
2. *(Exact boundary conformal factor on every rod)* Choosing the unique asymptotic-flatness normalization $k_{\mathrm{BM}} = (-1)^N / \det(\mathbf{K})$, the 3D base conformal factor $e^{2\nu_{\mathrm{ST}}}(\rho, z)$ approaches a **constant** on the interior of every rod $I_m$:
   $$\lim_{\rho \to 0^+,\, z \in I_m} e^{2\nu_{\mathrm{ST}}}(\rho, z) \;=\; \mathcal{R}_m \qquad (m = 1,\dots,N+1). \tag{3.6}$$
   In particular, $\mathcal{R}_1 = \mathcal{R}_{N+1} = 1$, guaranteeing automatic balance $c_L = c_R = 1$ of both semi-infinite axes.
3. *(Exact conical-balance criterion on every finite axis rod)* On every finite axis rod $I_m$ with primitive rod vector $v_m = (p_m, q_m) \in \mathbb{Z}^2$, the conical parameter $c_m^2 := \lim_{\rho\to 0^+,\, z\in I_m} \frac{\rho^2 e^{2\nu_{5D}}}{|v_m|^2}$ satisfies
   $$c_m^2 \;=\; \frac{\mathcal{R}_m^{(+)}}{(p_m + q_m)^2} \quad (p_m + q_m \neq 0), \qquad c_m^2 \;=\; \frac{\mathcal{R}_m^{(-)}}{(p_m - q_m)^2} \quad (p_m - q_m \neq 0), \tag{3.7}$$
   with $\mathcal{R}_m^{(+)} = 0$ if $p_m + q_m = 0$ and $\mathcal{R}_m^{(-)} = 0$ if $p_m - q_m = 0$. Since $\gcd(p_m, q_m) = 1$ implies $(p_m+q_m)^2 + (p_m-q_m)^2 = 2(p_m^2 + q_m^2) \ge 2$, at least one formula in (3.7) is non-degenerate for EVERY primitive integer rod vector. Thus **conical balance ($c_m = 1$) on $I_m$ holds if and only if $\mathcal{R}_m^{(+)} = (p_m + q_m)^2$ (when $p_m + q_m \neq 0$) or $\mathcal{R}_m^{(-)} = (p_m - q_m)^2$ (when $p_m - q_m \neq 0$)**.
4. *(Exact horizon surface gravity)* On every nondegenerate horizon rod $I_h$ with angular velocities $(\Omega_1^h, \Omega_2^h)$ and surface gravity $\kappa_h > 0$,
   $$\mathcal{R}_h^{(+)} \;=\; -\frac{(\Omega_1^h + \Omega_2^h)^2}{\kappa_h^2}, \qquad \mathcal{R}_h^{(-)} \;=\; -\frac{(\Omega_1^h - \Omega_2^h)^2}{\kappa_h^2}. \tag{3.8}$$
   Whenever $\Omega_1^h \pm \Omega_2^h \neq 0$, nondegeneracy ($\kappa_h > 0$) requires $\mathcal{R}_h^{(\pm)} < 0$ and fixes $\kappa_h = |\Omega_1^h \pm \Omega_2^h|/\sqrt{-\mathcal{R}_h^{(\pm)}}$.

**Proof.**
*(1)* Under $a_k \mapsto r_k a_k$, $b_k \mapsto s_k b_k$, we have $\alpha_k \mapsto r_k^{-2}\alpha_k$, $\beta_k \mapsto s_k^{-2}\beta_k$, so $\mathcal{M}_{\mathrm{reg}}(w_k)\eta_3 b_k = \tilde{\gamma}_k \alpha_k a_k$ implies $\tilde{\gamma}_k \mapsto r_k s_k \tilde{\gamma}_k$, while $a_k^T b_l/(w_l-w_k) \mapsto r_k s_l a_k^T b_l/(w_l-w_k)$. Hence $\mathbf{K} \mapsto D_r \mathbf{K} D_s$ with $D_r = \mathrm{diag}(r_1,\dots,r_N)$ and $D_s = \mathrm{diag}(s_1,\dots,s_N)$. The factor $\prod_{k=1}^N r_k s_k$ cancels identically between numerator and denominator of (3.5).

*(2)* Fix $z \in I_m = (w_{m-1}, w_m)$ and split $\{1,\dots,N\} = L_m \sqcup R_m$ where $L_m = \{1,\dots,m-1\}$ ($w_j < z$) and $R_m = \{m,\dots,N\}$ ($w_j > z$). As $\rho \to 0^+$:
- For $j \in L_m$: $t_j = \frac{2(z-w_j)}{\rho}(1+O(\rho^2))$, $\nu_j = -\frac{1}{z-w_j}(1+O(\rho^2))$, $t_j \nu_j = -\frac{2}{\rho}(1+O(\rho^2))$.
- For $j \in R_m$: $t_j = \frac{\rho}{2(w_j-z)}(1+O(\rho^2))$, $\nu_j = -\frac{1}{w_j-z}(1+O(\rho^2))$, $t_j \nu_j = -\frac{\rho}{2(w_j-z)^2}(1+O(\rho^2))$.

Substituting into (3.2):
- For $k, l \in L_m$: $\Gamma_{kk} = -\frac{\tilde{\gamma}_k}{2}\rho + O(\rho^3)$ and $\Gamma_{kl} = \frac{a_k^T b_l}{2(w_l - w_k)}\rho + O(\rho^3)$, i.e., $\Gamma_{L_m L_m} = \frac{\rho}{2}\mathbf{K}_{L_m L_m}(1 + O(\rho^2))$.
- For $k, l \in R_m$: $\Gamma_{kk} = -\frac{2\tilde{\gamma}_k(w_k-z)^2}{\rho} + O(\rho)$ and $\Gamma_{kl} = \frac{2(w_k-z)(w_l-z)\,a_k^T b_l}{(w_l-w_k)\rho} + O(\rho)$, i.e., $\Gamma_{R_m R_m} = \frac{2}{\rho} D_{R_m}(z)\mathbf{K}_{R_m R_m} D_{R_m}(z)(1 + O(\rho^2))$ with $D_{R_m}(z) = \mathrm{diag}(w_j - z)_{j \in R_m}$.
- For cross-blocks ($k \in L_m, l \in R_m$ or vice versa): $|t_k - t_l| = \frac{2(z - w_{\text{left}})}{\rho}(1+O(\rho^2))$, so $\Gamma_{L_m R_m} = O(\rho)$ and $\Gamma_{R_m L_m} = O(\rho)$.

By Schur's determinant identity, $\det\Gamma = \det(\Gamma_{R_m R_m})\det(\Gamma_{L_m L_m} - \Gamma_{L_m R_m}\Gamma_{R_m R_m}^{-1}\Gamma_{R_m L_m})$. Since $\Gamma_{L_m R_m}\Gamma_{R_m R_m}^{-1}\Gamma_{R_m L_m} = O(\rho)\cdot O(\rho)\cdot O(\rho) = O(\rho^3)$ is subleading by $O(\rho^2)$ relative to $\Gamma_{L_m L_m} = O(\rho)$, we obtain the exact leading asymptotic (note that even when $\det(\mathbf{K}_{L_m L_m})$ or $\det(\mathbf{K}_{R_m R_m})$ vanishes, e.g. on a static horizon rod, every product of entries in the Leibniz expansion scales as $\rho^{|L_m| - |R_m|}$ at leading order and the coefficient of $\rho^{|L_m|-|R_m|}$ is identically $2^{|R_m|-|L_m|}\bigl(\prod_{j\in R_m}(w_j-z)^2\bigr)\det(\mathbf{K}_{L_m L_m})\det(\mathbf{K}_{R_m R_m})$):
$$\det\Gamma(\rho, z) \;=\; 2^{N - 2(m-1)}\,\rho^{2(m-1) - N}\left(\prod_{j=m}^{N} (w_j - z)^2\right)\det\!\bigl(\mathbf{K}_{[1..m-1]}\bigr)\det\!\bigl(\mathbf{K}_{[m..N]}\bigr)\bigl(1 + O(\rho^2)\bigr).$$
Meanwhile,
$$\prod_{j=1}^{N}(t_j \nu_j) \;=\; (-1)^N\, 2^{2(m-1) - N}\,\rho^{N - 2(m-1)} \left(\prod_{j=m}^{N} \frac{1}{(w_j - z)^2}\right)\bigl(1 + O(\rho^2)\bigr).$$
Multiplying the two expressions cancels all powers of $2$, all powers of $\rho$, and all factors of $(w_j - z)^2$ identically! Thus $\lim_{\rho\to 0^+,\, z\in I_m} e^{2\nu_{\mathrm{ST}}} = (-1)^N k_{\mathrm{BM}} \det(\mathbf{K}_{[1..m-1]})\det(\mathbf{K}_{[m..N]})$. On $I_L$ ($m=1$), asymptotic flatness requires $e^{2\nu_{\mathrm{ST}}} \to 1$, fixing $k_{\mathrm{BM}} = (-1)^N/\det(\mathbf{K})$ and proving (3.6).

*(3)–(4)* Near any axis rod $I_m$ with primitive degenerating Killing vector $v_m = (p_m+q_m)\partial_\phi + (p_m-q_m)\partial_\psi$, we have $|v_m|^2 = O(\rho^2)$ and $\mathbf{g}(k, v_m) = O(\rho^2)$, $\mathbf{g}(\partial_\psi, v_m) = O(\rho^2)$. Evaluating the Kaluza–Klein metric (1.2) on $v_m$, the first two 1-forms $dt + \check{A}^0$ and $d\psi + \omega_3$ vanish on $v_m$ at $\rho = 0$ (hence contribute at most $O(\rho^4)$ to $|v_m|^2$), while $d\phi(v_m) = p_m + q_m$, leaving
$$|v_m|^2 \;=\; y^{-1} e^{-2U}\,\rho^2\,(p_m + q_m)^2 + O(\rho^4).$$
Since $e^{2\nu_{5D}} = y^{-1} e^{-2U} e^{2\nu_{\mathrm{ST}}}$, the factor $y^{-1} e^{-2U}$ cancels identically whenever $p_m + q_m \neq 0$, yielding
$$c_m^2 \;=\; \lim_{\rho\to 0^+,\, z\in I_m} \frac{\rho^2\, e^{2\nu_{5D}}}{|v_m|^2} \;=\; \frac{\lim_{\rho\to 0^+,\, z\in I_m} e^{2\nu_{\mathrm{ST}}}}{(p_m + q_m)^2} \;=\; \frac{\mathcal{R}_m^{(+)}}{(p_m + q_m)^2}.$$
If $p_m + q_m = 0$, then $v_m = \pm 2\partial_\psi$, so $\partial_\psi$ itself degenerates on $I_m$, forcing $y e^{2U} = -\det\mathcal{H} = O(\rho^2)$ and hence $e^{2\nu_{\mathrm{ST}}} = (y e^{2U}) e^{2\nu_{5D}} = O(\rho^2) \to 0$, i.e. $\mathcal{R}_m^{(+)} = 0$. Applying the identical argument to the dual Euler reduction $\tilde\psi \mapsto -\tilde\psi$ (which sends $v_m = (p_m, q_m) \mapsto (p_m, -q_m)$) gives the second equality in (3.7).

Similarly, on a nondegenerate horizon rod $I_h$ with null generator $\xi_h = \partial_t + (\Omega_1^h + \Omega_2^h)\partial_\phi + (\Omega_1^h - \Omega_2^h)\partial_\psi$, smoothness requires $\lim_{\rho\to 0^+} \frac{\rho^2 e^{2\nu_{5D}}}{|\xi_h|^2} = -\kappa_h^{-2}$. Since $\xi_h$ is null and orthogonal to $\partial_t, \partial_\psi$ on $I_h$, both $dt + \check{A}^0$ and $d\psi + \omega_3$ vanish on $\xi_h$ at $\rho = 0$ (whenever $\Omega_1^h + \Omega_2^h \neq 0$, so $\det\mathcal{H} > 0$ on $I_h$), leaving $|\xi_h|^2 = y^{-1} e^{-2U} \rho^2 (\Omega_1^h + \Omega_2^h)^2 + O(\rho^4)$ (with $y^{-1} e^{-2U} = -(\det\mathcal{H})^{-1} < 0$ inside the $(t,\psi)$-ergosurface). Cancelling $y^{-1} e^{-2U}$ gives $-\kappa_h^{-2} = \mathcal{R}_h^{(+)} / (\Omega_1^h + \Omega_2^h)^2$, proving (3.8). $\blacksquare$

### 3.3 Independent Corner-Residue Continuity Identity

By continuity of $|z_{\mathrm{LT}} - z_a| e^{2\nu_{\mathrm{LT}}}$ across every corner $z_a$ (`arXiv:2008.12761` App. B), together with $e^{2\mathring{\nu}_{\mathrm{LT}}} = -c_a^2 / h^a(z)$ on axis rods ($h^a = -\tilde{F}_{a,22}^{-1}$) and $e^{2\mathring{\nu}_{\mathrm{LT}}} = \kappa_h^{-2}/\gamma(z)$ on horizon rods ($\gamma = -\tilde{F}_{h,00}^{-1}$), the simple-pole residues $r_a^+ := \mathrm{Res}_{k=z_a} \tilde{F}_{a,22}(k) < 0$, $r_{a+1}^- := \mathrm{Res}_{k=z_a} \tilde{F}_{a+1,22}(k) > 0$ satisfy:
- **Axis–axis corner $z_a$:** $\frac{c_a^2}{|{h^a}'(z_a)|} = \frac{c_{a+1}^2}{|{h^{a+1}}'(z_a)|} \iff \frac{c_a^2}{c_{a+1}^2} = -\frac{r_{a+1}^-}{r_a^+}$ (note: the square on $c_a^2/c_{a+1}^2$ is exact even when rods are unbalanced; at conical balance $c_a = c_{a+1} = 1$ this reduces to $r_a^+ + r_{a+1}^- = 0$).
- **Axis–horizon corners $z_{h-1}, z_h$:** $\kappa_h^2 = \frac{r_h^-}{r_{h-1}^+} c_{h-1}^2 = \frac{r_h^+}{r_{h+1}^-} c_{h+1}^2$, where $r_h^- = \mathrm{Res}_{k=z_{h-1}} \tilde{F}_{h,00}(k) < 0$ and $r_h^+ = \mathrm{Res}_{k=z_h} \tilde{F}_{h,00}(k) > 0$.

Combined with Theorem 1 (which reconstructs $F_L(k)$ and hence all $F_a(k)$ algebraically from $\mathcal{M}_3(w)$), this gives a second, completely independent monodromy-level check of $c_m^2$ and $\kappa_h^2$ that agrees with Theorem 3 to 35–42 decimal digits across all test classes (`verify_all.py`, Block 3).

---

## 4. Compatible Input Domains and Regularity of Reconstruction (Theorem 4)

### 4.1 Local smoothness of the RH reconstruction and the reduction-ergosurface lemma

**Proposition 4.1 (Exact boundary reproduction and local Einstein equations).** *Let $\mathcal{M}_3(w)$ be generated by Theorem 2 from any solution of (2.3) with $\det(\mathbf{K}) \neq 0$. Then the algebraic Riemann–Hilbert reconstruction (3.3) satisfies:*
1. *(Exact $I_L$-axis recovery)* $\lim_{\rho\to 0^+,\, z < w_1} M_3(\rho, z) = \mathcal{M}_3(z)$ identically, with $M_3(\rho, z)$ and $e^{2\nu_{\mathrm{ST}}}(\rho, z)$ real-analytic in $(\rho^2, z)$ along $I_L$.
2. *(Exact 5D vacuum Einstein equations)* Everywhere on $\Omega := \{(\rho,z)\in (0,\infty)\times\mathbb{R} : \det\Gamma(\rho,z) \neq 0\}$, $M_3(\rho,z)$ satisfies $M_3^\sharp = M_3$, $\det M_3 = 1$, and the exact Ernst/Virasoro PDEs (1.9)–(1.10); integrating the exact closed 1-form (1.8) from $\mathbf{A}_\phi|_{I_L} = (0, 1)^T$ yields a real-analytic 5D metric solving $R_{MN} = 0$.
3. *(Smoothness across the reduction ergosurface $\mathcal{S}_\psi$)* Whenever a rotating horizon has $\Omega_1 + \Omega_2 \neq 0$, $e^{2\nu_{\mathrm{ST}}}$ changes sign from $+1$ on $I_L, I_R$ to $-(\Omega_1+\Omega_2)^2/\kappa_H^2 < 0$ on $I_H$, so $\det\Gamma(\rho, z)$ vanishes on a hypersurface $\mathcal{S}_\psi \subset \{\rho > 0\}$ enclosing $I_H$. On a regular 5D spacetime with $\det g_{AB} = -\rho^2 < 0$ on $\rho > 0$, $\mathcal{S}_\psi$ coincides identically with the $(t,\psi)$-reduction ergosurface $\{\det\mathcal{H} = 0\}$: the simple zero of $e^{2\nu_{\mathrm{ST}}}$ cancels the simple zero of $-\det\mathcal{H} = y e^{2U}$ in $e^{2\nu_{5D}} = e^{2\nu_{\mathrm{ST}}}/(-\det\mathcal{H}) > 0$. Moreover, for any point $(\rho, z)$ with $\rho > 0$, the quadratic polynomial $q(c) := \det\bigl(g|_{\mathrm{span}(\partial_t,\, \partial_\psi + c\partial_\phi)}\bigr)$ cannot vanish identically (since $\det g_{AB} = -\rho^2 \neq 0$), so it has at most two real roots; hence the three-chart Killing reduction atlas $\{\partial_\psi, \partial_\phi, \partial_{\tilde\phi}\}$ covers the entire exterior $\rho > 0$ without reduction singularities.

**Proof.**
*(1)* On $I_L = (-\infty, w_1)$, all $N$ poles satisfy $w_k > z$, so $t_k = \frac{\rho}{2(w_k-z)}(1+O(\rho^2))$ and $\Gamma(\rho,z) = \frac{1}{2\rho} D(z) \mathbf{K} D(z)(1 + O(\rho^2))$ with $D(z) = \mathrm{diag}(2(w_k - z))$. Therefore $t_k^{-1}(\Gamma^{-1})_{kl} = \frac{(\mathbf{K}^{-1})_{kl}}{w_l - z} + O(\rho^2)$ is smooth in $\rho^2$. Meanwhile, expanding $\mathcal{M}_{\mathrm{reg}}(w_k)\eta_3 b_k = \tilde{\gamma}_k \alpha_k a_k$ gives
$$Y_3\eta_3 b_k + \sum_{l \neq k} \frac{\alpha_l a_l (a_l^T b_k)}{w_k - w_l} = \tilde{\gamma}_k \alpha_k a_k \;\Longleftrightarrow\; Y_3 \eta_3 b_k + \sum_{l=1}^N (\alpha_l a_l)\mathbf{K}_{lk} = 0 \;\Longleftrightarrow\; Y_3 \sum_{k=1}^N \eta_3 b_k (\mathbf{K}^{-1})_{kl} = -\alpha_l a_l.$$
Substituting into (3.3) yields $\lim_{\rho\to 0^+,\, z < w_1} M_3(\rho, z) = Y_3 + \sum_{l=1}^N \frac{(-\alpha_l a_l) a_l^T \eta_3}{w_l - z} = Y_3 + \sum_{l=1}^N \frac{\alpha_l a_l a_l^T \eta_3}{z - w_l} = \mathcal{M}_3(z)$.
*(2)* By the Katsimpouri–Kleinschmidt–Virmani theorem (`arXiv:1211.3044` Sec. 4 and App. A; `arXiv:1408.0875` Sec. 4.1), the canonical factorization $\mathcal{M}_3(w) = A_-^\sharp(t) M_3 A_+(t)$ produces a solution $\mathcal{V}(t, x) = V(x) A_+(t, x)$ of the BM Lax pair wherever $\det\Gamma \neq 0$, whose compatibility condition is (1.9), and $e^{2\nu_{\mathrm{ST}}}$ in (3.3) integrates (1.10). Closure of (1.8) is the off-diagonal component of (1.9).
*(3)* On any 5D Lorentzian Killing metric with $\det g_{AB} = -\rho^2 < 0$, the plane $\mathrm{span}(\partial_t, \partial_\psi + c\partial_\phi)$ is degenerate iff $q(c) = g_{tt}(g_{\psi\psi} + 2c g_{\psi\phi} + c^2 g_{\phi\phi}) - (g_{t\psi} + c g_{t\phi})^2 = 0$. If $q(c) \equiv 0$, then $g_{tt} g_{\psi\psi} = g_{t\psi}^2$, $g_{tt} g_{\phi\phi} = g_{t\phi}^2$, and $g_{tt} g_{\psi\phi} = g_{t\psi} g_{t\phi}$, which implies $\det g_{AB} = 0$ (contradicting $\det g_{AB} = -\rho^2 < 0$). Hence $q(c)$ has at most two real roots, so at least one of $c \in \{0, \infty, 1\}$ (i.e. $\partial_\psi, \partial_\phi, \partial_{\tilde\phi}$) satisfies $\det\mathcal{H} \neq 0$. $\blacksquare$

---

### 4.2 Class I: Three-Rod Connected Nondegenerate Horizon ($S^3$ Topology, $N = 2$)

**Rod structure:** $I_L = (-\infty, w_1)$ with $v_L = (0,1)$, horizon $I_H = (w_1, w_2)$ with $\ell_H = 2(w_2 - w_1) > 0$, and $I_R = (w_2, +\infty)$ with $v_R = (1,0)$.

**Theorem 4A (Class I — Complete Characterization and Global Smoothness).**
1. *(Compatible inputs)* Fixing $z$-translation by $w_1 = -\ell_H/4$, $w_2 = +\ell_H/4$, the moduli space equations $F_L(k)^T = F_L(k)$ together with positivity $\ell_H > 0$ and Lorentzian/Riemannian signature $\tilde{F}_{L,22}(z) > 0$ ($z < z_1$), $\tilde{F}_{R,22}(z) > 0$ ($z > z_2$), $\tilde{F}_{H,00}(z) < 0$ ($z \in I_H$) admit a unique solution if and only if the ADM charges $(M, J_1, J_2)$ satisfy
   $$M > 0, \qquad |j_1| + |j_2| < 1 \qquad \left(j_i := J_i M^{-3/2}\sqrt{\tfrac{27\pi}{32}}\right), \tag{4.1}$$
   with the horizon rod length uniquely locked to the ADM charges by
   $$\ell_H \;=\; \frac{4M}{3\pi}\sqrt{\bigl(1 - (j_1+j_2)^2\bigr)\bigl(1 - (j_1-j_2)^2\bigr)} \;>\; 0. \tag{4.2}$$
   Equivalently, any $(\ell_H > 0, J_1 \in \mathbb{R}, J_2 \in \mathbb{R})$ is compatible and determines a unique $M > \frac{3\pi}{4}\ell_H$, bijectively parameterized by $(M > 0, |\omega_1| < 1, |\omega_2| < 1)$ via `arXiv:2008.12761` Sec. 5.5:
   $$j_1 = \frac{\omega_1(1-\omega_2^2)}{1-\omega_1^2\omega_2^2}, \qquad j_2 = \frac{\omega_2(1-\omega_1^2)}{1-\omega_1^2\omega_2^2}, \qquad \frac{3\pi\ell_H}{4M} = \frac{(1-\omega_1^2)(1-\omega_2^2)}{1-\omega_1^2\omega_2^2}. \tag{4.3}$$
2. *(Forward monodromy)* The moduli entering Theorem 2 are fixed explicitly by $\Omega_i = \omega_i\sqrt{3\pi/(8M)}$, $\chi_i(z_2) = 4J_i/\pi$, $b^L(z_1) = \Omega_2(\frac{8M}{3\pi}, -\frac{4J_1}{\pi})^T$, $b^R(z_2) = \Omega_1(-\frac{8M}{3\pi}, \frac{4J_2}{\pi})^T$, and $c_0 = \frac{1}{4}(\frac{4M}{3\pi} - \Omega_1\chi_1 - \ell_H)$. Theorem 2 produces the exact 2-pole monodromy $\mathcal{M}_3(w) = Y_3 + \frac{A_1^{(3)}}{w-w_1} + \frac{A_2^{(3)}}{w-w_2}$ (matching `arXiv:2510.02093` Eq. (3.11) symbolically for $J_2 = 0$, and generalizing it to arbitrary doubly-spinning $(J_1, J_2)$).
3. *(Global smoothness of RH reconstruction)* There are no finite axis rods, and Theorem 3 guarantees automatic balance $c_L = c_R = 1$ ($\mathcal{R}_1 = \mathcal{R}_3 = 1$) and finite positive surface gravity
   $$\kappa_H \;=\; \frac{|\Omega_1 \pm \Omega_2|}{\sqrt{-\mathcal{R}_2^{(\pm)}}} \;=\; \sqrt{\frac{3\pi}{8M}(1-\omega_1^2)(1-\omega_2^2)} \;>\; 0.$$
   Because the boundary data $F_L(2w)$ coincides identically with that of the doubly-spinning Myers–Perry black hole with mass parameter $m = \frac{4M}{3\pi}$ and spin parameters $l_i = \frac{3J_i}{2M}$ (satisfying $|l_1| + |l_2| < \sqrt{2m} \iff |j_1| + |j_2| < 1$), by Proposition 4.1 and uniqueness of the canonical BM factorization (equivalently Hollands–Yazadjiev uniqueness), the RH factorization reconstructs the exact doubly-spinning Myers–Perry black hole globally on $\rho > 0$. Consequently, the reconstructed exterior is globally smooth, real-analytic, asymptotically flat ($\mathbb{R}^{1,4}$), and CTC-free ($G_{ab}(\rho, z) \succ 0$ everywhere on $\rho > 0$), with a smooth nondegenerate $S^3$ horizon and smooth axis–horizon corners at $w_1, w_2$.

---

### 4.3 Class II: Four-Rod Connected Nondegenerate Horizon with One Finite Axis Rod ($N = 3$)

**Rod structure:** $I_L = (-\infty, w_1)$ with $v_L = (0,1)$, horizon $I_H = (w_1, w_2)$ of length $\ell_H = 2(w_2-w_1) > 0$, finite axis rod $I_D = (w_2, w_3)$ of length $\ell_D = 2(w_3 - w_2) > 0$ with primitive rod vector $v_D = (n, 1)$ ($n \in \mathbb{Z}$, the most general admissible vector obeying $|\det(v_D, v_R)| = 1$ up to sign/rod reflection), and $I_R = (w_3, +\infty)$ with $v_R = (1,0)$. The horizon topology is $L(n,1)$ (with $L(0,1) \cong S^1\times S^2$, $L(\pm 1, 1) \cong S^3$), and $I_D$ lifts to a noncontractible 2-disc.

#### Case II.A: $n = 0$ (Black Ring $S^1 \times S^2$)

**Theorem 4B (Class II, $n = 0$ — Forward Reconstruction, Monodromy Balance, and Global Smoothness).**
1. *(Compatible unbalanced inputs)* Parameterizing the general 4-parameter unbalanced moduli space in dimensionless units ($\lambda_H = \frac{3\pi\ell_H}{4M}$, $\lambda_D = \frac{3\pi\ell_D}{4M}$, $\omega_i = \Omega_i\sqrt{8M/(3\pi)}$, $j_i = J_i M^{-3/2}\sqrt{27\pi/32}$) following `arXiv:2008.12761` Sec. 5.6:
   - *Singly-spinning slice ($J_2 = 0$):* $(M > 0, \lambda_D > 0, \omega_1^2 < \frac{1}{1+\lambda_D})$, with $\omega_2 = 0$, $j_1 = \omega_1(1+\lambda_D)$, $\lambda_H = 1 - \omega_1^2(1+\lambda_D) > 0$, $f^D = f^L = 0$, $f^R = (-\omega_1, 0)^T$. In $C$-metric parameters $(b, c)$ ($0 < c \le b < 1$), $w_1 = -\frac{c}{2}\tilde\kappa^2$, $w_2 = \frac{c}{2}\tilde\kappa^2$, $w_3 = \frac{1}{2}\tilde\kappa^2$, and Theorem 2 reproduces the exact 3-pole Emparan–Reall monodromy (`arXiv:2510.02093` Eq. (4.10)) identically.
   - *Doubly-spinning family ($J_2 \neq 0$):* $(M > 0, \omega_1, t, \lambda_D)$ with $\omega_2^2 = \frac{t^2(1-\omega_1^2-\lambda_D(t-2+2\omega_1^2))}{(t-2+2\omega_1^2)(1-\omega_1^2(1+\lambda_D))} > 0$, $j_1, j_2$ given by `arXiv:2008.12761` Eq. (5.47), $f^D = \frac{\omega_2}{t}(1-\omega_1^2, -\omega_1\lambda_D)^T$, $f^L = \omega_2(1, -j_1)^T - f^D$, $f^R = \omega_1(-1, j_2)^T$, and $\lambda_H = 1 - \omega_1 j_1 - \omega_2 j_2 > 0$. Theorem 2 produces the exact 3-pole monodromy $\mathcal{M}_3(w)$ with $\det\mathcal{M}_3 \equiv 1$, rank-1 residues, and exact ADM charge matrix $Q_3$ for arbitrary $(J_1, J_2)$.
2. *(Monodromy conical-balance test)* Since $v_D = (0, 1)$ has $p_D + q_D = 1$ and $p_D - q_D = -1$, Theorem 3 yields $c_D^2 = \mathcal{R}_3^{(+)} = \mathcal{R}_3^{(-)}$. Explicitly:
   - On the singly-spinning slice (verified symbolically in `verify_all.py`, Block 1C),
     $$\mathcal{R}_3^{(+)} \;=\; \frac{(1+b)(1-c)^2}{(1-b)(1+c)^2} \;=\; 1 + \frac{2\bigl(b(1+c^2) - 2c\bigr)}{(1-b)(1+c)^2},$$
     so $\mathcal{R}_3^{(+)} = 1 \iff b = \frac{2c}{1+c^2} \iff \lambda_D = \frac{(1-\omega_1^2)^2}{\omega_1^2(2-\omega_1^2)}$ with $0 < \omega_1^2 < 1$.
   - On the generic doubly-spinning family, $\mathcal{R}_3^{(+)} = 1$ is equivalent to the exact algebraic balance law
     $$\omega_1^4 \lambda_D + \omega_1^2(1 + t\lambda_D) - 1 = 0 \;\Longleftrightarrow\; \lambda_D = \frac{1-\omega_1^2}{\omega_1^2(t + \omega_1^2)}, \tag{4.4}$$
     cutting out the exact 3-parameter compatible balanced domain
     $$M > 0, \qquad 0 < 1 - \omega_1^2 < t - 1, \qquad t < (1-\omega_1^2) + (1-\omega_1^2)^{-1}, \tag{4.5}$$
     together with its $J_2 = 0$ boundary $t = (1-\omega_1^2) + (1-\omega_1^2)^{-1}$ ($0 < \omega_1^2 < 1$).
3. *(Global smoothness of RH reconstruction on the balanced locus)* By the explicit bijection of `arXiv:2008.12761` Sec. 5.6.2, $\chi^2 = \frac{2M(1-\omega_1^2)}{3\pi\omega_1^2}$, $\mu = \frac{x - (1-\omega_1^2)}{x + (1-\omega_1^2)}$, $\nu = \frac{1-x}{1+x}$ ($x = \sqrt{(1-\omega_1^2)(t-1+\omega_1^2)}$), the balanced domain (4.5) maps bijectively onto the full regular balanced Pomeransky–Sen'kov parameter domain $\chi > 0, 0 \le \nu < \mu < 1$, and the forward boundary data $F_L(2w)$ matches the exact axis data of the balanced Pomeransky–Sen'kov (and for $\nu = 0$, Emparan–Reall) black ring. By Proposition 4.1 and Hollands–Yazadjiev uniqueness, the canonical RH factorization (3.3) reconstructs the exact balanced Pomeransky–Sen'kov (resp. Emparan–Reall) black ring globally on $\rho > 0$. Therefore, for every compatible balanced input in (4.5), the reconstructed spacetime has:
   - a globally smooth, asymptotically flat ($\mathbb{R}^{1,4}$), CTC-free exterior ($G_{ab} \succ 0$ and $e^{2\nu_{5D}} > 0$ on $\rho > 0$);
   - a smooth nondegenerate $S^1\times S^2$ horizon with $\kappa_H = |\Omega_1 \pm \Omega_2|/\sqrt{-\mathcal{R}_2^{(\pm)}} > 0$;
   - smooth regular semi-infinite axes ($c_L = c_R = 1$) and balanced finite 2-disc ($c_D = 1$);
   - smooth horizon–axis corners at $w_1, w_2$ and a smooth axis–axis corner at $w_3$ ($|\det(v_D, v_R)| = 1$ and $c_D = c_R = 1$).

#### Case II.B: $n \neq 0$ (Vacuum Black Lens $L(n, 1)$ and Monodromy Obstruction)

**Theorem 4C (Class II, $n \neq 0$ — Forward Monodromy and Conical-Balance Obstruction).**
1. *(Forward monodromy)* For any solution of the 4-parameter unbalanced black-lens moduli equations (`arXiv:2012.00381` Eqs. (12)–(15)) with $v_D = (n, 1)$, Theorem 2 constructs the exact 3-pole normalized monodromy $\mathcal{M}_3(w)$ and its $8\times 8$ $\mathrm{SO}(4,4)$ uplift (reproducing Sakamoto–Tomizawa's Chen–Teo monodromy `arXiv:2510.02093` Eq. (5.12) identically on the $J_2 = 0$ slice).
2. *(Monodromy conical-balance criterion and strict deficit obstruction)* By Theorem 3, conical balance on $I_D$ requires $\mathcal{R}_3^{(+)} = (n+1)^2$ for $n \neq -1$, and $\mathcal{R}_3^{(-)} = (n-1)^2$ for $n \neq +1$ (resolving the $p_D + q_D = 0$ degeneracy at $n = -1$, where $\mathcal{R}_3^{(+)} = 0$ identically while $\mathcal{R}_3^{(-)}/4 = c_D^2$). On both analytic singly-spinning branches of `arXiv:2012.00381`:
   - *Branch A ($J_2 = 0$, all $n \in \mathbb{Z}\setminus\{0\}$):* The compatible signature-regular domain is $v^2 < 1$, $t > |n|\sqrt{1-v^2}$ (`arXiv:2012.00381` Sec. 3.2, Branch 1), where
     $$r_D^+ + r_R^- = -\frac{C}{2\lambda_D(\lambda_H + \lambda_D)} < 0, \qquad C = \frac{t(1-v^2)^2\bigl[(n^2-1)t^2 + (t+1-v^2)(t^2 + n^2(1-v^2)) + t(1-v^2)(t+n^2)\bigr]}{(t^2 - n^2(1-v^2)^2)^2} > 0.$$
     Since $r_D^+ < 0$ and $r_R^- > 0$, we have $0 < r_R^- < -r_D^+$, hence by Theorem 3 and Section 3.3,
     $$0 \;<\; c_D^2 \;=\; -\frac{r_R^-}{r_D^+} \;=\; \frac{\mathcal{R}_3^{(+)}}{(n+1)^2} \;=\; \frac{\mathcal{R}_3^{(-)}}{(n-1)^2} \;<\; 1 \qquad (\text{with the nondegenerate sign at } n = \pm 1). \tag{4.6}$$
   - *Branch B ($J_2 + n J_1 = 0$, $n = \pm 1$ and $|n| \ge 2$):* On the compatible domain (`arXiv:2012.00381` Sec. 3.3), $C > 0$ strictly (explicitly $C = \frac{\lambda_H(1+2\lambda_D)}{1+\lambda_D} + \frac{\lambda_D(1 + 3\lambda_D(1+\lambda_D)(2+\lambda_D))}{(1+\lambda_D)(1+2\lambda_D)(1+\omega_1^2(1+2\lambda_D))} > 0$ for $n = \pm 1$), again yielding $0 < c_D^2 < 1$ strictly.

   Therefore, **no balanced regular singly-spinning 4-rod vacuum $L(n,1)$ black lens exists for any $n \neq 0$**: the monodromy balance functional $\mathcal{R}_3^{(+)} - (n+1)^2$ (resp. $\mathcal{R}_3^{(-)} - 4$ for $n = -1$) is strictly negative throughout the compatible signature-regular domain, diagnosing an unremovable conical deficit ($c_D < 1$) on $I_D$ purely from $\mathcal{M}_3(w)$ (consistent with `arXiv:2012.00381` for the generic doubly-spinning branch as well).

---

### 4.4 Class III: General $N$-Pole ($m \ge 1$ Finite Axis Rods) Regularity Criteria

**Theorem 4D (Class III — Arbitrary Admissible $N$-Pole Rod Structures).** *Consider any admissible 5D rod structure with $N \ge 2$ corners $w_1 < \dots < w_N$ ($z_a = 2w_a$), one connected nondegenerate horizon rod $I_h = (w_{h-1}, w_h)$, and $N - 2 \ge 1$ finite axis rods $I_m$ with primitive rod vectors $v_m = (p_m, q_m) \in \mathbb{Z}^2$ satisfying $|\det(v_a, v_{a+1})| = 1$ at every axis–axis corner. A set of boundary moduli $\{b^L_\mu(z_1), b^R_\mu(z_N), b^a_\mu(z_a), \Omega_i^h, \chi_i^h(z_h)\}$ produces via Theorem 2 a normalized BM monodromy $\mathcal{M}_3(w)$ whose Riemann–Hilbert reconstruction is regular on all axes, corners, and the nondegenerate horizon if and only if:*
1. *(Algebraic integrability / symmetry)* $F_L(k)^T = F_L(k)$ holds identically (yielding $\det\mathcal{M}_3 \equiv 1$, $\mathcal{M}_3^\sharp = \mathcal{M}_3$, and rank-1 simple-pole residues);
2. *(Lorentzian axis & Riemannian horizon signature)* $\tilde{F}_{a,22}(2z) > 0$ on every axis rod $I_a$ and $\tilde{F}_{h,00}(2z) < 0$ on $I_h$ (in particular $r_a^- > 0$, $r_a^+ < 0$ on axis rods, $r_h^- < 0$, $r_h^+ > 0$ on $I_h$, and $\det(\mathbf{K}) \neq 0$);
3. *(Monodromy conical balance on every finite axis rod)* For every finite axis rod $I_m \subset \hat{A}$,
   $$\mathcal{R}_m^{(+)} \;=\; (p_m + q_m)^2 \quad (\text{if } p_m + q_m \neq 0), \qquad \text{or} \qquad \mathcal{R}_m^{(-)} \;=\; (p_m - q_m)^2 \quad (\text{if } p_m - q_m \neq 0); \tag{4.7}$$
4. *(Bulk regularity)* On the exterior $\rho > 0$, the reconstructed $2\times 2$ axial Killing metric satisfies $G_{ab}(\rho, z) \succ 0$ (no CTCs) and $e^{2\nu_{5D}}(\rho, z) > 0$ (equivalently $\det\Gamma$ vanishes only on the $(t,\psi)$-reduction ergosurface $\mathcal{S}_\psi$ where $\det\mathcal{H} = 0$ cancels it smoothly).

*Illustration on $N = 4$ (5 rods, two finite axis rods) and solitons:* On the 5-rod generalized Weyl black hole with $I_2 = (w_1, w_2)$ ($v_2=(1,0)$), horizon $I_3 = (w_2, w_3)$, and $I_4 = (w_3, w_4)$ ($v_4=(0,1)$), Theorem 3 gives $c_2^2 = \mathcal{R}_2^{(+)}$ and $c_4^2 = \mathcal{R}_4^{(+)}$ matching the corner-residue ratios $-r_1^+/r_2^-$ and $-r_5^-/r_4^+$ to $4\times 10^{-42}$ (both $< 1$, as required by static uniqueness). Similarly, for the 3-rod Eguchi–Hanson soliton ($v_B = (1,1)$, $p_B + q_B = 2$), Theorem 3 immediately gives $\mathcal{R}_2^{(+)} = 1$, hence $c_B^2 = \frac{1}{(1+1)^2} = \frac{1}{4} \neq 1$, reproducing the conical bolt singularity purely from the 2-pole monodromy.

---

## 5. Independent Computational Verification Summary

All theorems, closed-form formulas, and bulk reconstructions are verified end-to-end by the self-contained script `verify_all.py` (exact output recorded in `verification_output.txt`):

| Verification Block | Scope & Tests | Key Quantitative Result |
|---|---|---|
| **Block 1 (SymPy symbolic)** | General Schur identity (1.6); Myers–Perry Master Bridge vs `2510.02093` Eq. (3.11); symbolic Emparan–Reall $\mathcal{R}_3$ and $\mathcal{R}_2$ | Exact symbolic identities (0 residual); $\mathcal{R}_3 = \frac{(1+b)(1-c)^2}{(1-b)(1+c)^2} = 1 \Leftrightarrow b = \frac{2c}{1+c^2}$; $\kappa_H^2|_{\mathrm{bal}} = \frac{(1-c)^2}{16c^2}$ |
| **Block 2 (50 dps forward residues)** | Closed-form $A_j^{(3)}, B_j^{(3)}$ & $8\times 8$ $\mathrm{SO}(4,4)$ uplift vs `2510.02093` Eqs. (4.10), (5.12); ADM $Q_3$ & $c_0 = -T^{(1)}_{12}-T^{(2)}_{22}$ on doubly-spinning MP & PS | $\max\|A_j^{(8)} - A_{j,\mathrm{ST}}^{(8)}\| \le 5.0\times 10^{-50}$; ADM $Q$, $c_0$, $\mathcal{M}_3\mathcal{M}_3^{-1} = I_3$, $\det\mathcal{M}_3=1$ all $\le 3.5\times 10^{-51}$ |
| **Block 3 (50 dps principal minors)** | Theorem 3 vs independent corner-residue ratios on Class I (doubly-spinning MP), Class II $n=0$ (static, ER, PS), Class II $n\in\{2,3,-2,-1\}$ (including degenerate $L(-1,1)$ via $\mathcal{M}_3^{(-)}$), Class III 5-rod ($N=4$), and Eguchi–Hanson | Exact match to $10^{-33}$–$10^{-52}$ across all 12 geometries; $L(-1,1)$ gives $\mathcal{R}_3^{(+)} = -1.4\times 10^{-104}$ and dual $\mathcal{R}_3^{(-)}/4 = c_D^2$ to $1.9\times 10^{-34}$; 5-rod $I_2, I_4$ err $\le 3.8\times 10^{-42}$; Eguchi–Hanson $c_B^2 = 0.25$ exact |
| **Block 4 (Black lens obstruction)** | 63 configs on $J_2 = 0$ ($n \in \{-3,\dots,4\}\setminus\{0\}$) + 18 configs on $J_2 + n J_1 = 0$ ($n = \pm 1$) | $0 < c_D^2 \le 0.3274 < 1$ strictly on all 81 compatible black-lens configurations |
| **Block 5 (Bulk RH & raw 5D $R_{MN} = 0$)** | Direct 2D bulk RH reconstruction (3.3) for doubly-spinning MP, balanced PS ring, and Chen–Teo $L(2,1)$ | Coset sym/det $\le 2.9\times 10^{-49}$, Virasoro $\le 1.2\times 10^{-35}$, raw 5D Ricci tensor $\max|R_{MN}| \le 3.4\times 10^{-14}$ |
| **Block 6 (Global exterior & CTC check)** | Path integration of (1.8) from $I_L$ onto $I_D$, $I_R$, and (via complex detour across $\mathcal{S}_\psi$) onto $I_H$; direct bulk $c_D^2$ limit; 60-point exterior grid | $I_R$ err $\le 1.6\times 10^{-8}$, $I_H$ detour err $\le 5.5\times 10^{-6}$, $I_D$ err $\le 6.2\times 10^{-7}$; bulk vs monodromy $c_D^2$ diff $\le 1.5\times 10^{-7}$ (both balanced $1.000000$ and unbalanced $1.344827$ PS rings); 60-pt exterior grid $\min\lambda(G_{\mathrm{ax}}) > 1.9\times 10^{-3} > 0$ (CTC-free) and $\min e^{2\nu_{5D}} > 0.23 > 0$ |

---

## References (All Directly Opened and Verified)

1. J.-i. Sakamoto and S. Tomizawa, *Description of Non-Spherical Black Holes in 5D Einstein Gravity via the Riemann-Hilbert Problem*, JHEP **01** (2026) 138, https://arxiv.org/abs/2510.02093
2. J. Lucietti and F. Tomlinson, *Moduli space of stationary vacuum black holes from integrability*, Adv. Theor. Math. Phys. **26** (2022) 371–433, https://arxiv.org/abs/2008.12761
3. J. Lucietti and F. Tomlinson, *On the nonexistence of a vacuum black lens*, JHEP **02** (2021) 005, https://arxiv.org/abs/2012.00381
4. J.-i. Sakamoto and S. Tomizawa, *Monodromy-Matrix Description of Extremal Multi-centered Black Holes*, https://arxiv.org/abs/2604.05696
5. H. Furugori, J.-i. Sakamoto, and S. Tomizawa, *Multi--black holes in Bertotti--Robinson spacetime*, https://arxiv.org/abs/2606.28232
6. D. Katsimpouri, A. Kleinschmidt, and A. Virmani, *Inverse Scattering and the Geroch Group*, JHEP **02** (2013) 011, https://arxiv.org/abs/1211.3044
7. B. Chakrabarty and A. Virmani, *Geroch Group Description of Black Holes*, JHEP **11** (2014) 068, https://arxiv.org/abs/1408.0875
8. J.-i. Sakamoto and S. Tomizawa, *Building multi-BTZ black holes through Riemann-Hilbert problem*, https://arxiv.org/abs/2506.19310

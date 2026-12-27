# Matching the Equal-Mass Sunrise Coactions at $D = 2$ (PC-009358)

## Executive Summary and Main Result

We determine the exact mathematical relationship between:
1. the coaction extracted for the finite two-dimensional coefficient of the equal-mass scalar two-loop sunrise integral from the $D = 2 - 2\varepsilon$ equivariant-gauge proposal of Claasen, Doroudiani, Duhr, Kleinschmidt, Lippert, Schlotterer, and Sohnle (`arXiv:2611.26679`), and
2. the strict $D = 2$ motivic Galois coaction constructed from relative cohomology of the sunrise graph and its elliptic curve by Tapušković (*Commun. Number Theory Phys.* **18**(2), 261–326, 2024; `arXiv:2303.17534`).

Working away from the singular kinematic locus $x = p^2/m^2 \in \{0, 1, 9, \infty\}$ (equivalently Euclidean $t = q_1^2/m^2 = -x \in \{0, -1, -9, \infty\}$), we make all conventions—kinematics, elliptic curves, periods, quasi-periods, Tate twists, and cut contours—explicitly comparable, and establish both the **exact agreement on the pro-unipotent core** and the **exact algebraic characterization of the two structural discrepancies** between the full strict $D = 2$ coaction and the regulated equivariant-gauge limit:

- **Main Theorem (Exact Matching and Discrepancy Decomposition).**
  1. **Period, curve-isogeny, and Tate-twist dictionary.** Tapušković's Feynman-parameter elliptic curve $\mathcal{E}_{\mathrm{FP}} = \{\Xi_G = 0\}$ and the maximal-cut elliptic curve $E_{\mathrm{MC}}$ are connected by an exact **2-isogeny** satisfying the classical level-2 modular polynomial $\Phi_2(j_{\mathrm{FP}}(x), j_{\mathrm{MC}}(x)) \equiv 0$ identically in $\mathbb{Q}(x)$, with modular parameter ratio $\tau_{\mathrm{FP}} = 2\tau_{\mathrm{MC}}$. Because a rational isogeny acts as a $\mathrm{GL}_2(\mathbb{Q})$ change of Betti basis, it cancels identically from both the motivic coaction in a fixed de Rham basis and the single-valued period matrix $\overline{\mathcal{P}}^{-1}\mathcal{P}$. Including the Leray tube factor $2\pi i$ (the Tate twist $(-1)$ in $0 \to \mathbb{Q}(0) \to E \to H^1(\mathcal{E})(-1) \to 0$), Tapušković's rank-3 period matrix factors uniquely into a left unipotent factor and a reductive semi-simple factor:
     $$\mathcal{P}_E(\tau) = \begin{pmatrix} P_{\mathrm{ell}}(\tau) & 0 \\ v(x)^T & 1 \end{pmatrix} = \underbrace{\begin{pmatrix} \mathds{1}_2 & 0 \\ u(\tau)^T & 1 \end{pmatrix}}_{\mathcal{P}_E^{\mathrm{u},\mathrm{left}}(\tau)} \cdot \underbrace{\begin{pmatrix} P_{\mathrm{ell}}(\tau) & 0 \\ 0 & 1 \end{pmatrix}}_{\mathcal{P}_E^{\mathrm{ss}}(\tau)},$$
     where $P_{\mathrm{ell}} = 2\pi i \begin{pmatrix} \omega_1 & \eta_1 \\ \omega_2 & \eta_2 \end{pmatrix}$, $v^T = (I_G,\, I_{G_{s(e_1)}})$, and $u^T = v^T P_{\mathrm{ell}}^{-1} = (u_1^{\mathrm{Tap}},\, u_2^{\mathrm{Tap}})$.
  2. **Essential $2\pi i$ normalization and absence of $\varepsilon/\varepsilon$ regulator anomalies.** To satisfy Claasen et al.'s boundary parity condition $\overline{\mathbf{Q}(-\varepsilon)} = \mathbf{Q}(\varepsilon)$ and obtain $\Gamma_1(6)$-equivariant single-valued cuts $\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)$, the canonical sunrise master integrals must carry the motivically weight-0 normalization $\frac{2\pi i}{\psi_1}$ (i.e. $\mathbf{J}^{\mathrm{Cl}} = \operatorname{diag}(1, 2i, 2i)(I_1, I_6, I_7)^T$ relative to Adams–Weinzierl's real basis). With this normalization and the diagonal scaling matrix $\mathbf{D}(\varepsilon) = \operatorname{diag}\!\big(4, (2\pi i\varepsilon)^2, 2\pi i\varepsilon\big)$ (satisfying $\overline{\mathbf{D}(-\varepsilon)} = \mathbf{D}(\varepsilon)$), every $1/\varepsilon$ and $1/\varepsilon^2$ pole from the double-tadpole and Baikov maximal cuts cancels identically in $\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)$, and every $O(\varepsilon)$ maximal-cut deformation ($f_2, f_4, \log 3, \zeta_3, \log(m^2/\mu^2)$) decouples completely in the $\varepsilon \to 0$ limit:
     $$\lim_{\varepsilon\to 0} \mathbf{D}(\varepsilon)^{-1} \mathbf{J}_{\mathrm{eqv}}(\tau,\varepsilon) = \begin{pmatrix} 1 \\ u_1^{\mathrm{Tap}}(\tau) \\ u_2^{\mathrm{Tap}}(\tau) \end{pmatrix}, \qquad \lim_{\varepsilon\to 0} \mathbf{D}(\varepsilon)^{-1} \mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon) \mathbf{D}(\varepsilon) = \begin{pmatrix} 1 & 0 & 0 \\ u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}} & 1 & 0 \\ u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}} & 0 & 1 \end{pmatrix}.$$
     Thus the regulated $D = 2 - 2\varepsilon$ formula has **zero dimensional-regularization anomaly** and **agrees identically** (both in the Eichler integrals of the weight-3 $\Gamma_1(6)$ cusp form $f_3(\tau)$ and in the Clausen boundary value $2\,\mathrm{Cl}_2(\pi/3)$) with the unipotent part $\mathcal{P}_E^{\mathrm{u},\mathrm{left}}$ of Tapušković's strict $D = 2$ motive $E$ (matching the unipotent factor $\mathcal{O}(U_\tau^{\mathrm{dR}})$ in the relative completion of $\Gamma_1(6)$ in Part II of Tapušković 2024).
  3. **Exact identification of the two structural discrepancies against Tapušković's full strict $D = 2$ coaction.**
     - **(i) Reductive $\mathrm{GL}_2$ truncation ($G_E^{\mathfrak{dr}} = U_E^{\mathfrak{dr}} \rtimes G_E^{\mathrm{red}} \twoheadrightarrow U_E^{\mathfrak{dr}}$):** Tapušković's strict $D = 2$ coaction $\Delta_{\mathrm{Tap}}^{\mathrm{full}}(I_G^{\mathfrak{m}}) = I_G^{\mathfrak{m}} \otimes K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} + I_{G_{s(e_1)}}^{\mathfrak{m}} \otimes K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} + I_{G\setminus e_3}^{\mathfrak{m}} \otimes I_{G, G\setminus e_3}^{\mathfrak{dr}}$ captures the full motivic Galois group $G_E^{\mathfrak{dr}} = U_E^{\mathfrak{dr}} \rtimes G_E^{\mathrm{red}}$ (with $G_E^{\mathrm{red}} \cong \mathrm{GL}_2$ generically), including the non-trivial reductive de Rham complete elliptic periods $K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}}$ and $K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}}$ (whose single-valued images are real-analytic modular forms involving $\mathbb{G}_2^*(\tau)$ and $\mathrm{Im}\,\tau$). Claasen et al.'s coaction captures only the pro-unipotent group $U$, sending the $2\times 2$ reductive block to $\mathds{1}_2$ as $\varepsilon \to 0$ ($K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} \mapsto 1$, $K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} \mapsto 0$).
     - **(ii) Equivariant-gauge (Betti-trivialized) vs. algebraic de Rham unipotent frame (conjugation by $\mathcal{P}_E^{\mathrm{ss}}$):** Even after restricting Tapušković's coaction to the pro-unipotent radical $U_E^{\mathfrak{dr}}$, the restriction in the undivided algebraic de Rham basis yields $\Delta_{\mathrm{Tap}}^{\mathrm{unip}}(I_G^{\mathfrak{m}}) = I_G^{\mathfrak{m}} \otimes 1 + 1^{\mathfrak{m}} \otimes \pi_U(I_{G, G\setminus e_3}^{\mathfrak{dr}})$, which keeps the elliptic periods $2\pi i\,\omega_1, 2\pi i\,\omega_2$ inside the right (de Rham) slot (making $\mathrm{s}(I_{G, G\setminus e_3}^{\mathfrak{dr}})$ $\Gamma_1(6)$-invariant, while breaking $\Delta \circ \partial_x = (\mathrm{id}\otimes\partial_x)\circ\Delta$ by the explicit obstruction $(\partial_x I_G^{\mathfrak{m}})\otimes 1 \neq 0$). By contrast, Claasen et al.'s equivariant gauge divides out $P_{\mathrm{ell}}$ first, placing the pure unipotent Eichler periods $u_a^{\mathrm{Tap}} - \overline{u_a^{\mathrm{Tap}}}$ alone in the right slot (making them $\Gamma_1(6)$-equivariant and restoring $\Delta \circ \partial_\tau = (\mathrm{id}\otimes\partial_\tau)\circ\Delta$).
  4. **Master Conjugation Identity.** With the cyclic permutation $\Pi = \begin{pmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 1 & 0 & 0 \end{pmatrix}$ aligning index order $(0, 1, 2) \leftrightarrow (\omega_G, \eta_G, \nu_0)$ and setting $\mathbf{U}_{\mathrm{Cl}}^{\mathrm{sv},(0)}(\tau) := \Pi\big(\lim_{\varepsilon\to 0} \mathbf{D}(\varepsilon)^{-1}\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)\mathbf{D}(\varepsilon)\big)^T \Pi^{-1}$, Tapušković's full strict $D = 2$ single-valued period matrix is recovered identically by conjugating Claasen et al.'s $\varepsilon \to 0$ single-valued cut matrix by the reductive semi-simple elliptic period matrix:
     $$\mathcal{P}_E^{\mathrm{sv}}(\tau) = \big(\overline{\mathcal{P}_E^{\mathrm{ss}}(\tau)}\big)^{-1} \cdot \mathbf{U}_{\mathrm{Cl}}^{\mathrm{sv},(0)}(\tau) \cdot \mathcal{P}_E^{\mathrm{ss}}(\tau),$$
     which simultaneously yields the explicit single-valued bridge formulas
     $$\mathrm{s}\!\left(I_{G, G\setminus e_3}^{\mathfrak{dr}}\right) = (2\pi i\,\omega_1)\big(u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}}\big) + (2\pi i\,\omega_2)\big(u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}}\big),$$
     $$\mathrm{s}\!\left(I_{G_{s(e_1)}, G\setminus e_3}^{\mathfrak{dr}}\right) = (2\pi i\,\eta_1)\big(u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}}\big) + (2\pi i\,\eta_2)\big(u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}}\big).$$

---

## 1. Kinematic, Period, and Curve-Isogeny Dictionary

### 1.1 Kinematics and Master Integrals at $D = 2$

Consider the scalar equal-mass two-loop sunrise graph $G$ with three internal edges of common mass $m > 0$ and external momentum $p$ (Minkowski signature, $x = p^2/m^2$) or $q_1$ (Euclidean signature in Tapušković, $t = q_1^2/m^2 = -x$). The singular kinematic locus is $x \in \{0, 1, 9, \infty\}$. Throughout we assume generic kinematics $x \in \mathbb{C}\setminus\{0, 1, 9, \infty\}$, and set $m = 1$ (restoring $m$-dependence in Section 3.4).

The first and second Symanzik polynomials of $G$ (with $m_1 = m_2 = m_3 = 1$, $t = -x$) are
$$\Psi_G(\alpha) = \alpha_1\alpha_2 + \alpha_2\alpha_3 + \alpha_3\alpha_1, \qquad \Xi_G(\alpha; x) = -x\,\alpha_1\alpha_2\alpha_3 + (\alpha_1 + \alpha_2 + \alpha_3)\Psi_G(\alpha).$$
In strictly $D = 2$ dimensions, the Feynman integral of Tapušković is
$$I_G(x) = \int_\sigma \frac{\Omega_G}{\Xi_G(\alpha; x)} = I_{10101}(2, x) =: S_0(x),$$
where $\sigma = \{[\alpha_1:\alpha_2:\alpha_3] \in \mathbb{P}^2(\mathbb{R}) : \alpha_i \ge 0\}$ (oriented so $S_0(x) > 0$ for $x < 9$) and $\Omega_G = \sum_{i=1}^3 (-1)^i \alpha_i \, d\alpha_1 \wedge \cdots \wedge \widehat{d\alpha_i} \wedge \cdots \wedge d\alpha_3$.

In Tapušković's Proposition 4.4 (CNTP 2024; Section 3.2 of `arXiv:2303.17534`), the second elliptic de Rham generator is obtained by subdividing edge $e_1$ once ($G_{s(e_1)}$ in $D = 2$), whose pullback integrand is $\eta_G = \pi_G^*\!\big(-\frac{\alpha_1\Psi_G}{\Xi_G}\omega_G\big)$. Comparing directly with the Feynman-parameter representation of the dotted sunrise integral $I_{20101}(2, x)$ (with propagator powers $\nu_1 = 2, \nu_3 = 1, \nu_5 = 1$, $\nu = 4$, $h = 2$, $D = 2$, so $\Gamma(\nu - hD/2)/(\Gamma(2)\Gamma(1)\Gamma(1)) = 1$, $\nu - (h+1)D/2 = 1$, $\nu - hD/2 = 2$):
$$I_{G_{s(e_1)}}(x) = -\int_\sigma \frac{\alpha_1\Psi_G}{\Xi_G^2}\,\Omega_G = -I_{20101}(2, x) =: -D_0(x).$$
By permutation symmetry of the three equal-mass edges,
$$D_0(x) = \frac{1}{3}\int_\sigma \frac{(\alpha_1+\alpha_2+\alpha_3)\Psi_G}{\Xi_G^2}\,\Omega_G = \frac{1}{3}\int_\sigma \frac{\Xi_G + x\alpha_1\alpha_2\alpha_3}{\Xi_G^2}\,\Omega_G = \frac{1}{3}\big(S_0(x) + x S_0'(x)\big),$$
which yields the exact identity
$$I_{G_{s(e_1)}}(x) = -\frac{1}{3}\big(S_0(x) + x S_0'(x)\big) \quad \Longleftrightarrow \quad S_0'(x) = -\frac{1}{x}S_0(x) - \frac{3}{x}I_{G_{s(e_1)}}(x). \tag{1.1}$$

The weight-0 generator in Tapušković (Lemma 4.3) is the image $\phi_{\mathrm{dR}}(\nu_0)$ under the face map $\mathrm{mot}_{G\setminus e_3} \to \mathrm{mot}_G$ of the $d = 4$ kinematic-free bubble integrand $\nu_0 = (\alpha_1 d\alpha_2 - \alpha_2 d\alpha_1)/(\alpha_1+\alpha_2)^2$, whose period is
$$I_{G\setminus e_3} = \int_0^\infty \frac{dv}{(1+v)^2} = 1.$$
In Adams–Weinzierl's $D = 2 - 2\varepsilon$ basis (`arXiv:1802.05020`), the corresponding sub-topology master integral (including the $\overline{\mathrm{MS}}$ factor $e^{2\gamma_E\varepsilon}$) is the normalized double tadpole
$$J_0(\varepsilon) = 4\varepsilon^2 e^{2\gamma_E\varepsilon} I_{20200}(4-2\varepsilon) = 4 e^{2\gamma_E\varepsilon}\Gamma(1+\varepsilon)^2 = 4 + \frac{2\pi^2}{3}\varepsilon^2 - \frac{8}{3}\zeta_3\varepsilon^3 + O(\varepsilon^4),$$
whose $\varepsilon^0$ coefficient is $J_0^{(0)} = 4 = 4\,I_{G\setminus e_3}$.

### 1.2 Exact 2-Isogeny Between Tapušković's Curve $\mathcal{E}_{\mathrm{FP}}$ and the Maximal-Cut Curve $E_{\mathrm{MC}}$

Two elliptic curves appear in the two papers:
- **Tapušković's Feynman-parameter curve** $\mathcal{E}_{\mathrm{FP}} = \{\Xi_G = 0\} \subset P^G$: setting $\alpha_3 = 1$, $\alpha_1 = u$, $\alpha_2 = v$, the equation $(u+1)v^2 + (u^2 + (3-x)u + 1)v + u(u+1) = 0$ defines the double cover $y^2 = D_{\mathrm{FP}}(u)$ with discriminant quartic
  $$D_{\mathrm{FP}}(u) = \big(u^2 + (3-x)u + 1\big)^2 - 4u(u+1)^2 = u^4 + 2(1-x)u^3 + (x^2-6x+3)u^2 + 2(1-x)u + 1.$$
- **Adams–Weinzierl's maximal-cut curve** $E_{\mathrm{MC}}$ (eq. (19) of `arXiv:1802.05020`):
  $$w^2 = D_{\mathrm{MC}}(z) = z(z+4)\big(z^2 + 2(1+x)z + (1-x)^2\big),$$
  with roots $z_1 = -4$, $z_2 = -(1+\sqrt{x})^2$, $z_3 = -(1-\sqrt{x})^2$, $z_4 = 0$.

**Proposition 1.1 (Exact 2-Isogeny).** *The $j$-invariants of $\mathcal{E}_{\mathrm{FP}}$ and $E_{\mathrm{MC}}$ are*
$$j_{\mathrm{FP}}(x) = \frac{(x-3)^3(x^3 - 9x^2 + 3x - 3)^3}{x^2(x-9)(x-1)^3}, \qquad j_{\mathrm{MC}}(x) = \frac{(x+3)^3(x^3 - 15x^2 + 75x + 3)^3}{x(x-9)^2(x-1)^6}, \tag{1.2}$$
*and they satisfy the classical level-2 modular polynomial identically in $\mathbb{Q}(x)$:*
$$\Phi_2\!\big(j_{\mathrm{FP}}(x),\, j_{\mathrm{MC}}(x)\big) \equiv 0. \tag{1.3}$$
*With the Adams–Weinzierl maximal-cut periods*
$$\psi_1(x) = \frac{4 K(k)}{(1+\sqrt{x})^{3/2}(3-\sqrt{x})^{1/2}}, \qquad \psi_2(x) = \frac{4i K(k')}{(1+\sqrt{x})^{3/2}(3-\sqrt{x})^{1/2}}, \qquad \tau_{\mathrm{MC}} = \frac{\psi_2}{\psi_1},$$
*where $k^2 = \frac{(z_3-z_2)(z_4-z_1)}{(z_3-z_1)(z_4-z_2)}$ and $k'^2 = 1 - k^2$, one has $j(\tau_{\mathrm{MC}}) = j_{\mathrm{MC}}(x)$, $j(2\tau_{\mathrm{MC}}) = j_{\mathrm{FP}}(x)$ (i.e. $\tau_{\mathrm{FP}} = 2\tau_{\mathrm{MC}}$), and the period lattice of $\omega_{\mathrm{FP}} = \mathrm{res}(\omega_G) = \frac{du}{\sqrt{D_{\mathrm{FP}}(u)}}$ is the index-2 sublattice*
$$\Lambda_{\mathrm{FP}} = \mathbb{Z}\,\psi_1 \oplus \mathbb{Z}\,(2\psi_2) \subset \Lambda_{\mathrm{MC}} = \mathbb{Z}\,\psi_1 \oplus \mathbb{Z}\,\psi_2. \tag{1.4}$$

*Proof.* Computing the classical quartic invariants $I = 12 a_4 a_0 - 3 a_3 a_1 + a_2^2$ and $J = 72 a_4 a_2 a_0 + 9 a_3 a_2 a_1 - 27 a_4 a_1^2 - 27 a_0 a_3^2 - 2 a_2^3$ for $D_{\mathrm{FP}}(u)$ and $D_{\mathrm{MC}}(z)$ directly yields (1.2). Substituting (1.2) into
$$\Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488 XY(X+Y) - 162000(X^2+Y^2) + 40773375 XY + 8748000000(X+Y) - 157464000000000$$
gives an identically zero numerator in $\mathbb{Q}[x]$ (verified symbolically in `verify_all.py`, Test 2). The Hauptmodul inversion $x = 9\frac{\eta(6\tau_{\mathrm{MC}})^8\eta(\tau_{\mathrm{MC}})^4}{\eta(2\tau_{\mathrm{MC}})^8\eta(3\tau_{\mathrm{MC}})^4}$ places $E_{\mathrm{MC}}$ over $X_1(6)$ with $j(\tau_{\mathrm{MC}}) = j_{\mathrm{MC}}(x)$; the $x \to 0$ pole orders ($j_{\mathrm{FP}} \sim q^{-2}$ vs. $j_{\mathrm{MC}} \sim q^{-1}$) uniquely select $\tau_{\mathrm{FP}} = 2\tau_{\mathrm{MC}}$ among the three 2-isogenous curves, confirmed to 45 digits together with the direct cycle integrals $\omega_1^{\mathrm{FP}} = \psi_1$, $\omega_2^{\mathrm{FP}} = 2\psi_2$ (`verify_all.py`, Test 2). $\square$

**Consequence for cohomology and coactions.** The degree-2 isogeny $\phi: \mathcal{E}_{\mathrm{FP}} \to E_{\mathrm{MC}}$ induces an isomorphism of rational motives / variations of Hodge structures $H^1(E_{\mathrm{MC}}; \mathbb{Q}) \xrightarrow{\sim} H^1(\mathcal{E}_{\mathrm{FP}}; \mathbb{Q})$. On period matrices it acts by left multiplication by the rational matrix $\operatorname{diag}(1, 2) \in \mathrm{GL}_2(\mathbb{Q})$, which cancels identically in the single-valued period matrix $\overline{\mathcal{P}}^{-1}\mathcal{P}$ (since $\overline{M} = M$ for $M \in \mathrm{GL}_2(\mathbb{Q})$) and leaves the de Rham Tannaka group $G_E^{\mathfrak{dr}} = \mathrm{Aut}^\otimes(\omega_{\mathrm{dR}})$ and motivic coaction in a fixed de Rham basis completely unchanged. Hence we may unambiguously use the Betti basis $(\omega_1, \omega_2) = (\psi_1, \psi_2)$ satisfying the Picard–Fuchs equation
$$L_2 \psi := \Big[x(x-1)(x-9)\frac{d^2}{dx^2} + (3x^2 - 20x + 9)\frac{d}{dx} + (x - 3)\Big]\psi = 0, \tag{1.5}$$
with Wronskian
$$W(x) = \psi_1 \psi_2' - \psi_2 \psi_1' = -\frac{6\pi i}{x(x-1)(x-9)}, \qquad \frac{d\tau}{dx} = \frac{W(x)}{\psi_1(x)^2}. \tag{1.6}$$

### 1.3 Quasi-Periods, Exact Legendre Relation, and Tapušković's Rank-3 Period Matrix

In Tapušković's equal-mass motive $E$ (Section 4.3.3, Theorem 4.6 of CNTP 2024), when $m_1 = m_2 = m_3$, the six intersection points $\mathcal{E}_{\mathrm{FP}} \cap D$ are 6-torsion points of $\mathcal{E}_{\mathrm{FP}}$, so the extension of $H^1(\mathcal{E}_{\mathrm{FP}})(-1)$ by $H^2(P^G)/[\mathcal{E}_{\mathrm{FP}}] \cong \mathbb{Q}(-1)^{\oplus 3}$ splits and the three $\log^{\mathfrak{m}}(m_i^2/m_j^2)$ terms in the generic-mass coaction vanish identically. Pulling back the relative cohomology exact sequence via the splitting $i: H^1(\mathcal{E}_{\mathrm{FP}})(-1) \to H^2(P^G\setminus \mathcal{E}_{\mathrm{FP}})$ produces a rank-3 object $E \in \mathcal{H}(S')$ fitting into
$$0 \longrightarrow \mathbb{Q}(0) \longrightarrow E \longrightarrow H^1(\mathcal{E}_{\mathrm{FP}})(-1) \longrightarrow 0. \tag{1.7}$$

With de Rham basis $\{[\pi_G^*\omega_G],\, [\eta_G],\, [\phi_{\mathrm{dR}}(\nu_0)]\}$ and Betti homology basis $\{T[\alpha],\, T[\beta],\, [\sigma_G]\}$ (where $T: H_1^B(\mathcal{E}_{\mathrm{FP}}) \to H_2^B(P^G\setminus\mathcal{E}_{\mathrm{FP}})$ is the Leray tube map, multiplying periods by $2\pi i = \mathrm{per}(\mathbb{L}^{\mathfrak{m}})$), the same differential relation (1.1) maps the holomorphic periods $\omega_a = \psi_a$ ($a = 1, 2$) to the quasi-periods of $\eta = \mathrm{res}(\eta_G)$:
$$\eta_a(x) = -\frac{1}{3}\big(\omega_a(x) + x\omega_a'(x)\big) \qquad (a = 1, 2). \tag{1.8}$$
Using (1.6), the exact Legendre relation in Tapušković's de Rham basis is
$$\omega_1\eta_2 - \eta_1\omega_2 = -\frac{x}{3}(\omega_1\omega_2' - \omega_2\omega_1') = -\frac{x}{3} W(x) = \frac{2\pi i}{(x-1)(x-9)}. \tag{1.9}$$

Therefore, the $3 \times 3$ period matrix of Tapušković's equal-mass sunrise motive $E$ is
$$\mathcal{P}_E = \begin{pmatrix} 2\pi i\,\omega_1 & 2\pi i\,\eta_1 & 0 \\ 2\pi i\,\omega_2 & 2\pi i\,\eta_2 & 0 \\ I_G & I_{G_{s(e_1)}} & 1 \end{pmatrix} = \begin{pmatrix} P_{\mathrm{ell}} & 0 \\ v^T & 1 \end{pmatrix}, \qquad P_{\mathrm{ell}} := 2\pi i \begin{pmatrix} \omega_1 & \eta_1 \\ \omega_2 & \eta_2 \end{pmatrix}, \qquad v^T := \big(I_G,\; I_{G_{s(e_1)}}\big). \tag{1.10}$$
*(Convention note: On p. 33 of Tapušković 2024, the display matrices $P_G^{\mathfrak{m}}$ and $P_G^{\mathfrak{dr}}$ omit the $\mathbb{L}^{\mathfrak{m}}$/$\mathbb{L}^{\mathfrak{dr}}$ factor in the top-left $2\times 2$ block by a minor typographical oversight; Theorem 4.6, eq. (58), includes the exact Tate twists $K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}}$ and $K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}}$, matching (1.7) and (1.10).)*

The full motivic coaction $\Delta_{\mathrm{Tap}}^{\mathrm{full}}(\mathcal{P}_E^{\mathfrak{m}}) = \mathcal{P}_E^{\mathfrak{m}} \otimes \mathcal{P}_E^{\mathfrak{dr}}$ of $G_E^{\mathfrak{dr}} = \mathrm{Aut}^\otimes(\omega_{\mathrm{dR}}|_{\langle E \rangle})$ has de Rham matrix
$$\mathcal{P}_E^{\mathfrak{dr}} = \begin{pmatrix} K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} & E_{1,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} & 0 \\ K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} & E_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} & 0 \\ I_{G, G\setminus e_3}^{\mathfrak{dr}} & I_{G_{s(e_1)}, G\setminus e_3}^{\mathfrak{dr}} & 1 \end{pmatrix}, \tag{1.11}$$
whose $(3, 1)$ entry is Tapušković's Theorem 4.6:
$$\Delta_{\mathrm{Tap}}^{\mathrm{full}}\!\left(I_G^{\mathfrak{m}}\right) = I_G^{\mathfrak{m}} \otimes K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} + I_{G_{s(e_1)}}^{\mathfrak{m}} \otimes K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} + I_{G\setminus e_3}^{\mathfrak{m}} \otimes I_{G, G\setminus e_3}^{\mathfrak{dr}}. \tag{1.12}$$
Its single-valued period matrix (Tapušković Appendix A, eq. (27)) is
$$\mathcal{P}_E^{\mathrm{sv}} := \mathrm{s}\!\left(\mathcal{P}_E^{\mathfrak{dr}}\right) = \overline{\mathcal{P}_E}^{-1}\mathcal{P}_E = \begin{pmatrix} \overline{P_{\mathrm{ell}}}^{-1} P_{\mathrm{ell}} & 0 \\ v^T - \overline{v}^T \overline{P_{\mathrm{ell}}}^{-1} P_{\mathrm{ell}} & 1 \end{pmatrix}. \tag{1.13}$$

### 1.4 Semi-Simple / Unipotent Factorization of $\mathcal{P}_E$

Factoring $\mathcal{P}_E$ into its left unipotent and right semi-simple factors gives
$$\mathcal{P}_E = \underbrace{\begin{pmatrix} \mathds{1}_2 & 0 \\ u^T & 1 \end{pmatrix}}_{\mathcal{P}_E^{\mathrm{u},\mathrm{left}}} \cdot \underbrace{\begin{pmatrix} P_{\mathrm{ell}} & 0 \\ 0 & 1 \end{pmatrix}}_{\mathcal{P}_E^{\mathrm{ss}}}, \qquad u^T = \big(u_1^{\mathrm{Tap}},\, u_2^{\mathrm{Tap}}\big) := v^T P_{\mathrm{ell}}^{-1}. \tag{1.14}$$
Using (1.8), (1.9), and (1.1), we compute $u^T = v^T P_{\mathrm{ell}}^{-1}$ explicitly! Since $\det P_{\mathrm{ell}} = (2\pi i)^2 (\omega_1\eta_2 - \eta_1\omega_2) = (2\pi i)^3 / ((x-1)(x-9))$,
$$P_{\mathrm{ell}}^{-1} = \frac{(x-1)(x-9)}{(2\pi i)^2} \begin{pmatrix} \eta_2 & -\eta_1 \\ -\omega_2 & \omega_1 \end{pmatrix}.$$
Multiplying on the left by $v^T = (S_0,\; -\frac{1}{3}(S_0 + x S_0'))$ and substituting $\eta_a = -\frac{1}{3}(\psi_a + x\psi_a')$ and $\frac{x(x-1)(x-9)}{3} = -\frac{2\pi i}{W}$:
$$u_1^{\mathrm{Tap}} = \frac{(x-1)(x-9)}{(2\pi i)^2}\left[-\frac{x}{3}\big(S_0\psi_2' - S_0'\psi_2\big)\right] = \frac{1}{2\pi i W}\big(\psi_2' S_0 - \psi_2 S_0'\big) = \frac{1}{2\pi^2 i}\left[\frac{\pi}{\psi_1}S_0 - \tau\frac{d}{d\tau}\!\left(\frac{\pi}{\psi_1}S_0\right)\right], \tag{1.15}$$
$$u_2^{\mathrm{Tap}} = \frac{(x-1)(x-9)}{(2\pi i)^2}\left[\frac{x}{3}\big(S_0\psi_1' - S_0'\psi_1\big)\right] = \frac{1}{2\pi i W}\big(\psi_1 S_0' - \psi_1' S_0\big) = \frac{1}{\pi}\left[\frac{1}{2\pi i}\frac{d}{d\tau}\!\left(\frac{\pi}{\psi_1}S_0\right)\right]. \tag{1.16}$$
From (1.13) and (1.14), the single-valued period matrix satisfies the exact identity
$$\mathcal{P}_E^{\mathrm{sv}} = \big(\overline{\mathcal{P}_E^{\mathrm{ss}}}\big)^{-1} \begin{pmatrix} \mathds{1}_2 & 0 \\ u^T - \overline{u}^T & 1 \end{pmatrix} \mathcal{P}_E^{\mathrm{ss}} = \begin{pmatrix} \overline{P_{\mathrm{ell}}}^{-1} P_{\mathrm{ell}} & 0 \\ (u^T - \overline{u}^T) P_{\mathrm{ell}} & 1 \end{pmatrix}, \tag{1.17}$$
so the third row of $\mathcal{P}_E^{\mathrm{sv}}$ is identically
$$\mathrm{s}\!\left(I_{G, G\setminus e_3}^{\mathfrak{dr}}\right) = (2\pi i\,\omega_1)\big(u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}}\big) + (2\pi i\,\omega_2)\big(u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}}\big), \tag{1.18a}$$
$$\mathrm{s}\!\left(I_{G_{s(e_1)}, G\setminus e_3}^{\mathfrak{dr}}\right) = (2\pi i\,\eta_1)\big(u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}}\big) + (2\pi i\,\eta_2)\big(u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}}\big). \tag{1.18b}$$

---

## 2. Claasen et al.'s Equivariant-Gauge Coaction for the Equal-Mass Sunrise in $D = 2 - 2\varepsilon$

### 2.1 Canonical Basis, Critical $2\pi i$ Normalization, and Equivariant Gauge

In $D = 2 - 2\varepsilon$, the equal-mass sunrise subsector of the kite family (`arXiv:1802.05020`, cited directly in Claasen et al. `arXiv:2611.26679`) has three master integrals. Starting from Adams–Weinzierl's $\varepsilon$-factorized basis $(I_1, I_6, I_7)^T$ (multiplied by $e^{2\gamma_E\varepsilon}$ to eliminate $\gamma_E$), we define the **motivically weight-0 normalized canonical basis**
$$\mathbf{J}^{\mathrm{Cl}}(\tau, \varepsilon) := \operatorname{diag}(1, 2i, 2i)\begin{pmatrix} I_1 \\ I_6 \\ I_7 \end{pmatrix} = \begin{pmatrix} 4\varepsilon^2 e^{2\gamma_E\varepsilon} I_{20200}(4-2\varepsilon) \\[4pt] \varepsilon^2 \dfrac{2\pi i}{\psi_1} e^{2\gamma_E\varepsilon} I_{10101}(2-2\varepsilon, x) \\[6pt] \varepsilon e^{-\varepsilon L_{\mathrm{inhom}}} \dfrac{1}{2\pi i}\dfrac{d}{d\tau}\!\left(e^{\varepsilon L_{\mathrm{inhom}}} \dfrac{2\pi i}{\psi_1} e^{2\gamma_E\varepsilon} I_{10101}(2-2\varepsilon, x)\right) \end{pmatrix}, \tag{2.1}$$
where $L_{\mathrm{inhom}} = \ln\!\big(\frac{(x-1)(x-9)}{3\sqrt{-x}}\big) = I(f_2; q)$.

The canonical differential equation is $d\mathbf{J}^{\mathrm{Cl}} = \varepsilon \widetilde{\mathbf{A}}^{\mathrm{Cl}}(\tau)\,\mathbf{J}^{\mathrm{Cl}}$ with
$$\widetilde{\mathbf{A}}^{\mathrm{Cl}}(\tau) = 2\pi i\, d\tau \begin{pmatrix} 0 & 0 & 0 \\ 0 & -f_2(\tau) & 1 \\ \frac{i}{2} f_3(\tau) & f_4(\tau) & -f_2(\tau) \end{pmatrix}, \tag{2.2}$$
where $f_k(\tau)$ ($k = 2, 3, 4$) are the modular forms of weight $k$ for $\Gamma_1(6)$ expressed in terms of the weight-1 Eisenstein basis $e_1(\tau) = E_1(\tau; \chi_0, \chi_{-3})$ and $e_2(\tau) = E_1(2\tau; \chi_0, \chi_{-3})$:
$$f_2 = -6(e_1^2 + 6 e_1 e_2 - 4 e_2^2) = -\frac{1}{2} + O(q), \quad f_3 = 36\sqrt{3}(e_1^3 - e_1^2 e_2 - 4 e_1 e_2^2 + 4 e_2^3) = -3\sqrt{3}\,q + O(q^2), \quad f_4 = 324 e_1^4 = \frac{1}{4} + O(q).$$
Eliminating $J_2$ and using (1.5)–(1.6) yields the exact $D = 2 - 2\varepsilon$ inhomogeneous Picard–Fuchs equation for $S(x,\varepsilon) = e^{2\gamma_E\varepsilon} I_{10101}(2-2\varepsilon, x)$ (verified symbolically in `verify_all.py`, Test 1):
$$x(x-1)(x-9) S'' + \big[(3x^2 - 20x + 9) + \varepsilon(3x^2 - 10x - 9)\big] S' + (1+2\varepsilon)\big[(x-3) + \varepsilon(x+1)\big] S = -\frac{3}{2} J_0(\varepsilon). \tag{2.3}$$

**Proposition 2.1 (Exact Equivariant Gauge for the Equal-Mass Sunrise).** *Under $\Gamma = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \Gamma_1(6)$ ($\tau \mapsto \Gamma\cdot\tau = \frac{a\tau+b}{c\tau+d}$), the canonical connection (2.2) transforms by the $\tau$-dependent cocycle*
$$\widetilde{\mathbf{Z}}_\Gamma(\tau, \varepsilon) = \begin{pmatrix} 1 & 0 & 0 \\ 0 & (c\tau+d)^{-1} & 0 \\ 0 & -\frac{c}{2\pi i\varepsilon} & c\tau+d \end{pmatrix}.$$
*The gauge transformation*
$$\mathbf{R}_{\mathrm{eqv}}(\tau, \varepsilon) = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & -2\pi i\varepsilon\tau \\ 0 & 0 & 1 \end{pmatrix}, \qquad \mathbf{J}_{\mathrm{eqv}}(\tau, \varepsilon) := \mathbf{R}_{\mathrm{eqv}}(\tau, \varepsilon)\mathbf{J}^{\mathrm{Cl}}(\tau, \varepsilon), \tag{2.4}$$
*converts $\widetilde{\mathbf{Z}}_\Gamma(\tau, \varepsilon)$ into the $\tau$-independent $\Gamma_1(6)$ representation*
$$\mathbf{Z}_\Gamma(\varepsilon) = \mathbf{R}_{\mathrm{eqv}}(\Gamma\cdot\tau, \varepsilon)\widetilde{\mathbf{Z}}_\Gamma(\tau, \varepsilon)\mathbf{R}_{\mathrm{eqv}}(\tau, \varepsilon)^{-1} = \begin{pmatrix} 1 & 0 & 0 \\ 0 & a & -2\pi i\varepsilon b \\ 0 & -\frac{c}{2\pi i\varepsilon} & d \end{pmatrix}, \tag{2.5}$$
*which satisfies $\mathbf{Z}_{\Gamma_1\Gamma_2}(\varepsilon) = \mathbf{Z}_{\Gamma_1}(\varepsilon)\mathbf{Z}_{\Gamma_2}(\varepsilon)$ and $\overline{\mathbf{Z}_\Gamma(-\varepsilon)} = \mathbf{Z}_\Gamma(\varepsilon)$. The resulting connection*
$$\mathbf{A}_{\mathrm{eqv}}(\tau, \varepsilon) = \mathbf{R}_{\mathrm{eqv}}(\varepsilon\widetilde{\mathbf{A}}^{\mathrm{Cl}})\mathbf{R}_{\mathrm{eqv}}^{-1} + (d\mathbf{R}_{\mathrm{eqv}})\mathbf{R}_{\mathrm{eqv}}^{-1} = 2\pi i\varepsilon\, d\tau \begin{pmatrix} 0 & 0 & 0 \\ -\frac{i}{2}(2\pi i\varepsilon\tau) f_3 & -f_2 - 2\pi i\varepsilon\tau f_4 & -(2\pi i\varepsilon\tau)^2 f_4 \\ \frac{i}{2} f_3 & f_4 & -f_2 + 2\pi i\varepsilon\tau f_4 \end{pmatrix} \tag{2.6}$$
*transforms strictly $\Gamma_1(6)$-equivariantly: $\mathbf{A}_{\mathrm{eqv}}(\Gamma\cdot\tau, \varepsilon) = \mathbf{Z}_\Gamma(\varepsilon)\mathbf{A}_{\mathrm{eqv}}(\tau, \varepsilon)\mathbf{Z}_\Gamma(\varepsilon)^{-1}$.*

*Proof.* Direct matrix multiplication using $ad - bc = 1$ and $f_k(\Gamma\cdot\tau) = (c\tau+d)^k f_k(\tau)$ ($k=2,3,4$); verified symbolically in `verify_all.py`, Test 1. $\square$

### 2.2 Exact $D = 2 - 2\varepsilon$ Baikov Maximal Cuts and Boundary Factorization $\mathbf{N}(i\infty,\varepsilon) = \mathbf{M}(\varepsilon)\mathbf{Q}(\varepsilon)$

In Claasen et al. (`arXiv:2611.26679`, eqs. (8), (15)–(16)), a fundamental solution matrix of cut integrals in equivariant gauge factors as
$$\mathbf{P}_{\mathrm{eqv}}(\tau, \varepsilon) = \mathbf{U}_{\mathrm{eqv}}(\tau, \varepsilon)\mathbf{M}(\varepsilon)\mathbf{Q}(\varepsilon), \qquad \mathbf{U}_{\mathrm{eqv}}(\tau, \varepsilon) = \operatorname{Pexp}\!\int_{i\infty}^\tau \mathbf{A}_{\mathrm{eqv}}(\tau_1, \varepsilon), \tag{2.7}$$
where $\mathbf{Q}(\varepsilon)$ is a Laurent series in $\varepsilon$ with coefficients in $\mathbb{Q}_{\mathrm{alg}}(2\pi i)$ obeying $\overline{\mathbf{Q}(-\varepsilon)} = \mathbf{Q}(\varepsilon)$, and $\mathbf{M}(\varepsilon) = \mathds{1}_3 + O(\varepsilon)$ carries transcendental constants with non-trivial coaction.

Because $J_0$ is annihilated by both 3-propagator maximal cuts and has zero differential equation, $\mathbf{U}_{\mathrm{eqv}}$, $\mathbf{M}$, and $\mathbf{Q}$ are all block lower-triangular with a $1\times 1$ top-left block and a $2\times 2$ lower-right maximal-cut block. We determine **every** entry of $\mathbf{M}(\varepsilon)$ and $\mathbf{Q}(\varepsilon)$ through the orders controlling the finite $D = 2$ sunrise coefficient:

1. **Row 0 (double-tadpole sector):** $J_0(\varepsilon) = 4 e^{2\gamma_E\varepsilon}\Gamma(1+\varepsilon)^2 = 4\exp\!\big(2\sum_{k\ge 2}\frac{(-1)^k}{k}\zeta_k\varepsilon^k\big)$. Separating even-zeta powers of $2\pi i$ into $\mathbf{Q}$ and odd zetas into $\mathbf{M}$ yields
   $$M_{00}(\varepsilon) = \exp\!\left(-2\sum_{k\ge 1}\frac{\zeta_{2k+1}}{2k+1}\varepsilon^{2k+1}\right) = 1 - \frac{2}{3}\zeta_3\varepsilon^3 + O(\varepsilon^5). \tag{2.8}$$

2. **Maximal-cut $2\times 2$ block from exact $D = 2 - 2\varepsilon$ Baikov cuts:** In loop-by-loop Baikov parameterization, the two independent homogeneous solutions of (2.3) for $0 < x < 1$ are given by the exact integrals
   $$\mathcal{C}_2(x, \varepsilon) = x^\varepsilon \int_{z_2}^{z_3} \frac{dz}{(-z)^{1/2}(z+4)^{1/2+\varepsilon}\big((z-z_2)(z_3-z)\big)^{1/2+\varepsilon}} \xrightarrow{\varepsilon\to 0} \frac{1}{2}\psi_1(x),$$
   $$\mathcal{C}_1(x, \varepsilon) = x^\varepsilon \int_{z_3}^{0} \frac{dz}{(-z)^{1/2}(z+4)^{1/2+\varepsilon}\big((z-z_2)(z-z_3)\big)^{1/2+\varepsilon}} \xrightarrow{\varepsilon\to 0} \frac{1}{2i}\psi_2(x),$$
   verified directly to satisfy (2.3) at generic $\varepsilon \neq 0$ (`verify_all.py`, Test 4). Expanding as $x \to 0^+$ ($x = 9q + O(q^2)$, $z_2, z_3 = -1 \mp 2\sqrt{x} - x$) via the method of regions and Legendre's duplication formula yields exact closed forms (with $\psi_1(0) = 2\pi/\sqrt{3}$):
   $$\frac{2\mathcal{C}_2(x, \varepsilon)}{2\pi/\sqrt{3}} = 3^{-\varepsilon}\frac{\Gamma(1-2\varepsilon)}{\Gamma(1-\varepsilon)^2}\big(1 + O(q)\big), \tag{2.9a}$$
   $$\frac{2i\mathcal{C}_1(x, \varepsilon)}{2\pi/\sqrt{3}} = \frac{i}{2\pi\varepsilon} 3^{-\varepsilon}\left[\frac{\Gamma(1+\varepsilon)\Gamma(1-2\varepsilon)}{\Gamma(1-\varepsilon)}\big(1 + O(q)\big) - q^\varepsilon\, T(\varepsilon)\big(1 + O(q)\big)\right], \tag{2.9b}$$
   where
   $$T(\varepsilon) := (-2\pi\varepsilon)\frac{\sqrt{3}}{2\pi}\,3^{\varepsilon} 9^{\varepsilon} 4^{-1/2-\varepsilon}\frac{\Gamma(\tfrac{1}{2})\Gamma(-2\varepsilon)}{\Gamma(\tfrac{1}{2}-2\varepsilon)}\,{}_2F_1\!\left(\tfrac{1}{2}+\varepsilon, \tfrac{1}{2}; \tfrac{1}{2}-2\varepsilon; \tfrac{1}{4}\right) = 1 - \frac{\pi^2}{3}\varepsilon^2 - 6\zeta_3\varepsilon^3 - \frac{11\pi^4}{90}\varepsilon^4 + O(\varepsilon^5). \tag{2.10}$$
   Crucially, the $O(\varepsilon^1)$ coefficient of $T(\varepsilon)$ vanishes identically, and the $O(\varepsilon^2)$ coefficient $-\frac{\pi^2}{3}$ is purely a rational multiple of $(2\pi i)^2$ (belonging to $\mathbf{Q}$). Including the two-loop 3-propagator cut measure factor $(2\pi i)^3/i^2 \propto i$ (so the physical geometric maximal cuts approach $i\psi_1$ and $i\psi_2$ at $\varepsilon \to 0$) and taking the tangentially regularized limit $\tau \to i\infty$ ($q^\varepsilon \to 1$, $2\pi i\varepsilon\tau \to 0$), the $2\times 2$ maximal-cut boundary matrix factors as $\mathbf{N}^{\mathrm{mc}}(i\infty, \varepsilon) = \mathbf{M}^{\mathrm{mc}}(\varepsilon)\mathbf{Q}^{\mathrm{mc}}(\varepsilon)$ with
   $$\mathbf{M}^{\mathrm{mc}}(\varepsilon) = c_{\mathrm{mc}}(\varepsilon)\mathds{1}_2 + O(\varepsilon^3\zeta_3), \qquad \mathbf{Q}^{\mathrm{mc}}(\varepsilon) = \begin{pmatrix} -2\pi\varepsilon^2\big(1 + O(\pi^2\varepsilon^2)\big) & -\frac{2\pi^2 i}{3}\varepsilon^3 + O(\pi^4 i\,\varepsilon^5) \\[4pt] \pi\varepsilon^2\big(1 + O(\pi^2\varepsilon^2)\big) & i\varepsilon\big(1 + O(\pi^2\varepsilon^2)\big) \end{pmatrix}, \tag{2.11}$$
   where $c_{\mathrm{mc}}(\varepsilon) = 3^{-\varepsilon}$ (or $48^{-\varepsilon}$ if the Baikov $\Gamma(\frac{1}{2}-\varepsilon)^{-2}$ prefactor is absorbed) is a **scalar** multiple of $\mathds{1}_2$ through $O(\varepsilon^2)$. Every entry of $\mathbf{Q}^{\mathrm{mc}}(\varepsilon)$ satisfies $\overline{\mathbf{Q}^{\mathrm{mc}}(-\varepsilon)} = \mathbf{Q}^{\mathrm{mc}}(\varepsilon)$ identically (even powers of $\varepsilon$ carry real coefficients $-2\pi, \pi$, while odd powers of $\varepsilon$ carry purely imaginary coefficients $i, -\frac{2\pi^2 i}{3}$), and off-diagonal maximal-cut entries of $\mathbf{M}^{\mathrm{mc}}(\varepsilon)$ vanish through $O(\varepsilon^2)$ and first appear at $O(\varepsilon^3\zeta_3)$.

3. **Column 0 (sunrise boundary values at $x = 0$, $\tau \to i\infty$):** From the exact $x = 0$ boundary value (`arXiv:1704.08895`, eq. (1945)):
   $$S_0(0) = \frac{\sqrt{3}}{i}\big(\mathrm{Li}_2(r_3) - \mathrm{Li}_2(r_3^{-1})\big) = \frac{4}{\sqrt{3}}\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right), \qquad r_3 = e^{2\pi i/3},$$
   together with $\psi_1(0) = 2\pi/\sqrt{3}$, $f_2(i\infty) = -\frac{1}{2}$, and the analyticity of $S(x,\varepsilon)$ at $x = 0$ (so $\frac{d}{d\tau}(\frac{2\pi i}{\psi_1}S) \to 0$ as $q \to 0$), we obtain
   $$\mathbf{J}_{\mathrm{eqv}}(i\infty, \varepsilon) = \begin{pmatrix} 4 + O(\varepsilon^2) \\[4pt] 4i\,\mathrm{Cl}_2(\pi/3)\,\varepsilon^2 + O(\varepsilon^3) \\[4pt] -2i\,\mathrm{Cl}_2(\pi/3)\,\varepsilon^2 + O(\varepsilon^3) \end{pmatrix}. \tag{2.12}$$
   Because $J_{\mathrm{eqv}, 0}(i\infty, \varepsilon) = 4 + O(\varepsilon^2)$ and $4i\,\mathrm{Cl}_2(\pi/3) = 3\big(\mathrm{Li}_2(r_3) - \mathrm{Li}_2(r_3^{-1})\big)$ is purely imaginary, the $(1, 0)$ and $(2, 0)$ entries of $\mathbf{M}(\varepsilon)$ are
   $$M_{10}(\varepsilon) = i\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right)\varepsilon^2 + O(\varepsilon^3) = \frac{3}{4}\big(\mathrm{Li}_2(r_3) - \mathrm{Li}_2(r_3^{-1})\big)\varepsilon^2 + O(\varepsilon^3), \qquad M_{20}(\varepsilon) = 0\cdot \varepsilon - \frac{i}{2}\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right)\varepsilon^2 + O(\varepsilon^3). \tag{2.13}$$
   Crucially, in $\mathbf{M}^{\mathrm{sv}}(\varepsilon) = \mathbf{M}(\varepsilon)\overline{\mathbf{M}(-\varepsilon)^{-1}}$, the $O(\varepsilon^2)$ weight-2 constant gives
   $$M_{10}^{\mathrm{sv}}(\varepsilon) = \varepsilon^2\big(M_{10}^{(2)} - \overline{M_{10}^{(2)}}\big) + O(\varepsilon^3) = 2i\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right)\varepsilon^2 + O(\varepsilon^3) \neq 0, \tag{2.14}$$
   reproducing the non-zero Bloch–Wigner single-valued dilogarithm $\mathrm{sv}(\mathrm{Li}_2(r_3) - \mathrm{Li}_2(r_3^{-1})) = 2(\mathrm{Li}_2(r_3) - \mathrm{Li}_2(r_3^{-1}))$!

### 2.3 Why the $2\pi i/\psi_1$ Normalization Is Mandatory (Failure of the Real $\pi/\psi_1$ Basis)

If one instead kept Adams–Weinzierl's un-rotated real basis $(I_1, I_6, I_7)^T$ (using $\pi/\psi_1$ without the factor of $2i$ on $(I_6, I_7)$), then:
1. $M_{10}^{(2)} = \frac{1}{2}\mathrm{Cl}_2(\pi/3)$ would be **real**, forcing $M_{10}^{(2)} - \overline{M_{10}^{(2)}} = 0$ and falsely annihilating the Clausen boundary constant in $\mathbf{M}^{\mathrm{sv}}$;
2. the physical maximal cuts (with measure factor $i$) would yield $\overline{\mathbf{Q}^{\mathrm{mc}}(-\varepsilon)} = -\mathbf{Q}^{\mathrm{mc}}(\varepsilon)$, violating Claasen et al.'s condition $\overline{\mathbf{Q}(-\varepsilon)} = \mathbf{Q}(\varepsilon)$;
3. the resulting single-valued matrix $\mathbf{P}^{\mathrm{sv}}$ would **violate $\Gamma_1(6)$-equivariance**!

Explicitly, write the leading Adams–Weinzierl equivariant-gauge functions as
$$\mathcal{J}_1(\tau) := 2\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right) - (2\pi i)^2 \int_{i\infty}^\tau \tau_1 f_3(\tau_1)\,d\tau_1 = \frac{\pi}{\psi_1}S_0 - \tau\frac{d}{d\tau}\!\left(\frac{\pi}{\psi_1}S_0\right), \tag{2.15a}$$
$$\mathcal{J}_2(\tau) := (2\pi i)\int_{i\infty}^\tau f_3(\tau_1)\,d\tau_1 = \frac{1}{2\pi i}\frac{d}{d\tau}\!\left(\frac{\pi}{\psi_1}S_0\right). \tag{2.15b}$$
Under the cusp stabilizers $\Gamma_{1/2} = \begin{pmatrix} -5 & 3 \\ -12 & 7 \end{pmatrix} \in \Gamma_1(6)$ and $\Gamma_{1/3} = \begin{pmatrix} -5 & 2 \\ -18 & 7 \end{pmatrix} \in \Gamma_1(6)$, the holomorphic Eichler vector $(\mathcal{J}_1, \mathcal{J}_2)$ acquires exact non-zero period-polynomial cocycle shifts (`verify_all.py`, Test 7):
$$\delta_{\Gamma_{1/2}}(\mathcal{J}_1,\, \mathcal{J}_2) = \big(+4\pi^2 i,\; -6\pi\big), \qquad \delta_{\Gamma_{1/3}}(\mathcal{J}_1,\, \mathcal{J}_2) = \big(-4\pi^2 i,\; +6\pi\big).$$
Because $\delta\mathcal{J}_1 \in i\mathbb{R}$ is purely imaginary and $\delta\mathcal{J}_2 \in \mathbb{R}$ is purely real, cancellation of the unipotent monodromy requires the sign combination $(\mathcal{J}_1 + \overline{\mathcal{J}_1},\; \mathcal{J}_2 - \overline{\mathcal{J}_2})$, which is produced **precisely** by the motivic $2\pi i/\psi_1$ normalization (2.1), whereas the naive real basis produces $(\mathcal{J}_1 - \overline{\mathcal{J}_1},\; \mathcal{J}_2 + \overline{\mathcal{J}_2})$, which doubles the cocycle shift and breaks $\Gamma_1(6)$-equivariance by exact errors $(2\pi^2, 3\pi)$.

---

## 3. Exact $\varepsilon \to 0$ Extraction and Proof of the Main Matching Theorem

### 3.1 Exact Leading Expansion of $\mathbf{U}_{\mathrm{eqv}}$, $\mathbf{P}^{\mathrm{sv}}$, and $\Delta_{\mathrm{Claasen}}$

Expanding $\mathbf{U}_{\mathrm{eqv}}(\tau, \varepsilon) = \operatorname{Pexp}\!\int_{i\infty}^\tau \mathbf{A}_{\mathrm{eqv}}(\tau_1, \varepsilon)$ from (2.6) (since $f_3(\tau) = -3\sqrt{3}q + O(q^2)$ vanishes at $i\infty$, the integrals of $f_3$ and $\tau_1 f_3$ are absolutely convergent):
$$\mathbf{U}_{\mathrm{eqv}}(\tau, \varepsilon) = \begin{pmatrix} 1 & 0 & 0 \\ \varepsilon^2 u_{10}(\tau) + O(\varepsilon^3) & 1 + O(\varepsilon) & O(\varepsilon^3) \\ \varepsilon u_{20}(\tau) + O(\varepsilon^2) & O(\varepsilon) & 1 + O(\varepsilon) \end{pmatrix}, \tag{3.1}$$
where
$$u_{10}(\tau) = -\frac{i}{2}(2\pi i)^2 \int_{i\infty}^\tau \tau_1 f_3(\tau_1)\,d\tau_1 = \frac{i}{2}\Big(\mathcal{J}_1(\tau) - 2\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right)\Big), \qquad u_{20}(\tau) = +\frac{i}{2}(2\pi i)\int_{i\infty}^\tau f_3(\tau_1)\,d\tau_1 = \frac{i}{2}\mathcal{J}_2(\tau).$$
Notice that the $(1, 2)$ entry of $\mathbf{A}_{\mathrm{eqv}}$ starts at $O(\varepsilon^3)$ and both the $O(\varepsilon^1)$ and $O(\varepsilon^2)$ parts of $\mathbf{A}_{\mathrm{eqv}}$ are lower-triangular, so $U_{\mathrm{eqv}, 12}(\tau, \varepsilon) = O(\varepsilon^3)$ identically!

Combining (2.8), (2.11), (2.13), (2.14), and (3.1) in Claasen et al.'s single-valued fundamental matrix $\mathbf{P}^{\mathrm{sv}}(\tau, \varepsilon) = \mathbf{U}_{\mathrm{eqv}}(\tau, \varepsilon)\mathbf{M}^{\mathrm{sv}}(\varepsilon)\overline{\mathbf{U}_{\mathrm{eqv}}(\tau, -\varepsilon)^{-1}}$:
- $(1, 0)$ entry at $O(\varepsilon^2)$: $(-\varepsilon)^2 = +\varepsilon^2$ gives $u_{10}(\tau) - \overline{u_{10}(\tau)} + M_{10}^{\mathrm{sv},(2)} = \frac{i}{2}(\mathcal{J}_1 - 2\mathrm{Cl}_2(\frac{\pi}{3})) - (-\frac{i}{2})(\overline{\mathcal{J}_1} - 2\mathrm{Cl}_2(\frac{\pi}{3})) + 2i\mathrm{Cl}_2(\frac{\pi}{3}) = \frac{i}{2}\big(\mathcal{J}_1(\tau) + \overline{\mathcal{J}_1(\tau)}\big)$!
- $(2, 0)$ entry at $O(\varepsilon^1)$: $(-\varepsilon)^1 = -\varepsilon$ gives $u_{20}(\tau) + \overline{u_{20}(\tau)} = \frac{i}{2}\mathcal{J}_2(\tau) + (-\frac{i}{2})\overline{\mathcal{J}_2(\tau)} = \frac{i}{2}\big(\mathcal{J}_2(\tau) - \overline{\mathcal{J}_2(\tau)}\big)$!
- $(1, 2)$ entry is $O(\varepsilon^3)$ (both $U_{\mathrm{eqv}, 12}$ and $M_{12}^{\mathrm{sv}}$ are $O(\varepsilon^3)$); $(2, 1)$ entry is $O(\varepsilon)$; diagonal entries are $1 + O(\varepsilon)$.

Hence, to the exact orders governing the finite $D = 2$ sunrise coefficients:
$$\mathbf{J}_{\mathrm{eqv}}(\tau, \varepsilon) = \begin{pmatrix} 4 + O(\varepsilon^2) \\[4pt] \varepsilon^2 \cdot 2i\,\mathcal{J}_1(\tau) + O(\varepsilon^3) \\[4pt] \varepsilon \cdot 2i\,\mathcal{J}_2(\tau) + O(\varepsilon^2) \end{pmatrix}, \qquad \mathbf{P}^{\mathrm{sv}}(\tau, \varepsilon) = \begin{pmatrix} 1 + O(\varepsilon^3) & 0 & 0 \\[4pt] \varepsilon^2 \cdot \frac{i}{2}\big(\mathcal{J}_1(\tau) + \overline{\mathcal{J}_1(\tau)}\big) + O(\varepsilon^3) & 1 + O(\varepsilon) & O(\varepsilon^3) \\[4pt] \varepsilon \cdot \frac{i}{2}\big(\mathcal{J}_2(\tau) - \overline{\mathcal{J}_2(\tau)}\big) + O(\varepsilon^2) & O(\varepsilon) & 1 + O(\varepsilon) \end{pmatrix}. \tag{3.2}$$

### 3.2 Proof of the Exact Unipotent Limit and Master Conjugation Identity

Introduce the diagonal rescaling matrix
$$\mathbf{D}(\varepsilon) := \operatorname{diag}\!\Big(4,\;\; (2\pi i\varepsilon)^2,\;\; 2\pi i\varepsilon\Big), \tag{3.3}$$
which satisfies $\overline{\mathbf{D}(-\varepsilon)} = \mathbf{D}(\varepsilon)$ identically. Comparing (1.15)–(1.16) with (2.15a)–(2.15b), we obtain the exact pure-$(2\pi i)$ normalization identities:
$$u_1^{\mathrm{Tap}}(\tau) = \frac{1}{2\pi^2 i}\,\mathcal{J}_1(\tau) = \frac{2i\,\mathcal{J}_1(\tau)}{(2\pi i)^2}, \qquad u_2^{\mathrm{Tap}}(\tau) = \frac{1}{\pi}\,\mathcal{J}_2(\tau) = \frac{2i\,\mathcal{J}_2(\tau)}{2\pi i}, \tag{3.4}$$
and taking complex conjugates ($\overline{(2\pi i)^{-2}} = +(2\pi i)^{-2}$, $\overline{(2\pi i)^{-1}} = -(2\pi i)^{-1}$):
$$u_1^{\mathrm{Tap}}(\tau) - \overline{u_1^{\mathrm{Tap}}(\tau)} = \frac{2i\big(\mathcal{J}_1(\tau) + \overline{\mathcal{J}_1(\tau)}\big)}{(2\pi i)^2}, \qquad u_2^{\mathrm{Tap}}(\tau) - \overline{u_2^{\mathrm{Tap}}(\tau)} = \frac{2i\big(\mathcal{J}_2(\tau) - \overline{\mathcal{J}_2(\tau)}\big)}{2\pi i}. \tag{3.5}$$

Now apply $\mathbf{D}(\varepsilon)^{-1}$ to $\mathbf{J}_{\mathrm{eqv}}(\tau,\varepsilon)$ and conjugate $\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)$ by $\mathbf{D}(\varepsilon)$ (`verify_all.py`, Test 5):
- $(1, 0)$ entry: $(2\pi i\varepsilon)^{-2} \cdot \big[\varepsilon^2 \frac{i}{2}(\mathcal{J}_1 + \overline{\mathcal{J}_1}) + O(\varepsilon^3)\big] \cdot 4 = u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}} + O(\varepsilon)$.
- $(2, 0)$ entry: $(2\pi i\varepsilon)^{-1} \cdot \big[\varepsilon \frac{i}{2}(\mathcal{J}_2 - \overline{\mathcal{J}_2}) + O(\varepsilon^2)\big] \cdot 4 = u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}} + O(\varepsilon)$.
- $(1, 2)$ entry: $(2\pi i\varepsilon)^{-2} \cdot O(\varepsilon^3) \cdot (2\pi i\varepsilon) = O(\varepsilon^2) \to 0$.
- $(2, 1)$ entry: $(2\pi i\varepsilon)^{-1} \cdot O(\varepsilon) \cdot (2\pi i\varepsilon)^2 = O(\varepsilon^2) \to 0$.
- Diagonal entries: $1 + O(\varepsilon) \to 1$.

Taking $\varepsilon \to 0$ therefore yields the **exact finite $D = 2$ limits**:
$$\lim_{\varepsilon\to 0} \mathbf{D}(\varepsilon)^{-1}\mathbf{J}_{\mathrm{eqv}}(\tau,\varepsilon) = \begin{pmatrix} 1 \\ u_1^{\mathrm{Tap}}(\tau) \\ u_2^{\mathrm{Tap}}(\tau) \end{pmatrix}, \qquad \lim_{\varepsilon\to 0} \mathbf{D}(\varepsilon)^{-1}\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)\mathbf{D}(\varepsilon) = \begin{pmatrix} 1 & 0 & 0 \\ u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}} & 1 & 0 \\ u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}} & 0 & 1 \end{pmatrix}. \tag{3.6}$$

Recall that Claasen et al.'s period matrix places master integrals (de Rham forms) along rows and cut contours (Betti cycles) along columns, whereas Tapušković's $\mathcal{P}_E$ places Betti cycles along rows and de Rham forms along columns, with index order $(\omega_G, \eta_G, \nu_0)$ instead of $(\nu_0, \omega_G, \eta_G)$. Applying transposition and the cyclic permutation $\Pi = \begin{pmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 1 & 0 & 0 \end{pmatrix}$ defines
$$\mathbf{U}_{\mathrm{Cl}}^{\mathrm{sv},(0)}(\tau) := \Pi \left(\lim_{\varepsilon\to 0} \mathbf{D}(\varepsilon)^{-1}\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)\mathbf{D}(\varepsilon)\right)^{\!T} \Pi^{-1} = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ u_1^{\mathrm{Tap}} - \overline{u_1^{\mathrm{Tap}}} & u_2^{\mathrm{Tap}} - \overline{u_2^{\mathrm{Tap}}} & 1 \end{pmatrix} = \big(\overline{\mathcal{P}_E^{\mathrm{u},\mathrm{left}}}\big)^{-1} \mathcal{P}_E^{\mathrm{u},\mathrm{left}}. \tag{3.7}$$
Combining (3.7) with (1.17) immediately proves the **Master Conjugation Identity**:
$$\mathcal{P}_E^{\mathrm{sv}}(\tau) = \big(\overline{\mathcal{P}_E^{\mathrm{ss}}(\tau)}\big)^{-1} \cdot \mathbf{U}_{\mathrm{Cl}}^{\mathrm{sv},(0)}(\tau) \cdot \mathcal{P}_E^{\mathrm{ss}}(\tau), \tag{3.8}$$
together with the explicit bridge formulas (1.18a)–(1.18b).

### 3.3 Exact Coaction Comparison, Galois Group Restriction, and Differential Compatibility

Reading off the leading $\varepsilon$-coefficients of Claasen et al.'s coaction $\Delta_{\mathrm{Claasen}}(\mathbf{J}_{\mathrm{eqv}}^{\mathfrak{m}}) = \mathbf{P}^{\mathfrak{v}} \mathbf{J}_{\mathrm{eqv}}^{\mathfrak{m}}$ (`arXiv:2611.26679`, eq. (16), where $Y^{\mathfrak{v}} X^{\mathfrak{m}} \equiv X^{\mathfrak{m}} \otimes Y^{\mathfrak{v}}$) in the rescaled basis $\mathbf{D}(\varepsilon)^{-1}\mathbf{J}_{\mathrm{eqv}}^{\mathfrak{m}}$ gives, at $\varepsilon \to 0$:
$$\Delta_{\mathrm{Claasen}}\!\big((u_a^{\mathrm{Tap}})^{\mathfrak{m}}\big) = (u_a^{\mathrm{Tap}})^{\mathfrak{m}} \otimes 1^{\mathfrak{v}} + 1^{\mathfrak{m}} \otimes (u_a^{\mathrm{Tap}})^{\mathfrak{v}} \qquad (a = 1, 2), \tag{3.9}$$
with single-valued realizations $\mathrm{sv}\big((u_a^{\mathrm{Tap}})^{\mathfrak{v}}\big) = u_a^{\mathrm{Tap}} - \overline{u_a^{\mathrm{Tap}}}$.

We now compare (3.9) systematically against Tapušković's strict $D = 2$ coaction (1.12):

1. **Full motivic Galois group $G_E^{\mathfrak{dr}} = U_E^{\mathfrak{dr}} \rtimes G_E^{\mathrm{red}}$ vs. pro-unipotent group $U$:**
   The Tannakian group of the rank-3 equal-mass sunrise motive $E$ sits in the short exact sequence
   $$1 \longrightarrow U_E^{\mathfrak{dr}} \longrightarrow G_E^{\mathfrak{dr}} \longrightarrow G_E^{\mathrm{red}} \longrightarrow 1,$$
   where generically $G_E^{\mathrm{red}} = \mathrm{Aut}^\otimes(\omega_{\mathrm{dR}}|_{\langle H^1(\mathcal{E})(-1)\rangle}) \cong \mathrm{GL}_2$ (containing the Tate character $\chi = \det: \mathrm{GL}_2 \to \mathbb{G}_m$ acting on $\mathbb{L}^{\mathfrak{dr}}$) and $U_E^{\mathfrak{dr}} = \mathrm{Hom}(H^1_{\mathrm{dR}}(\mathcal{E})(-1), \mathbb{Q}(0)) \cong \mathbb{G}_a^2$. Tapušković's coaction (1.12) encodes the **full** group $G_E^{\mathfrak{dr}}$, so its first two terms $I_G^{\mathfrak{m}} \otimes K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} + I_{G_{s(e_1)}}^{\mathfrak{m}} \otimes K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}}$ carry non-trivial reductive $\mathrm{GL}_2$ matrix coefficients (whose single-valued images are Brown's real-analytic modular forms involving $\mathbb{G}_2^*(\tau)$ and $\mathrm{Im}\,\tau$). By contrast, Claasen et al.'s coaction encodes only the pro-unipotent group $U$: in (3.6)–(3.7) the $2\times 2$ maximal-cut block collapses to $\mathds{1}_2$, killing the entire reductive $\mathrm{GL}_2$ coaction ($K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} \mapsto 1$, $K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}} \mapsto 0$). The resulting discrepancy between $\Delta_{\mathrm{Tap}}^{\mathrm{full}}$ and its pro-unipotent restriction $\Delta_{\mathrm{Tap}}^{\mathrm{unip}}$ is explicitly non-zero: under $\mathrm{per}\otimes\mathrm{s}$,
   $$(\mathrm{per}\otimes\mathrm{s})\!\Big(\Delta_{\mathrm{Tap}}^{\mathrm{full}}(I_G^{\mathfrak{m}}) - \Delta_{\mathrm{Tap}}^{\mathrm{unip}}(I_G^{\mathfrak{m}})\Big) = I_G\big(\mathrm{s}(K_1^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}}) - 1\big) + I_{G_{s(e_1)}}\mathrm{s}(K_{2,\eta}^{\mathfrak{dr}}\mathbb{L}^{\mathfrak{dr}}) \neq 0.$$

2. **Pro-unipotent restriction in the algebraic de Rham basis vs. equivariant-gauge (relative-completion) frame:**
   Let $\pi_U: \mathcal{O}(G_E^{\mathfrak{dr}}) \twoheadrightarrow \mathcal{O}(U_E^{\mathfrak{dr}})$ be the Hopf-algebra surjection dual to $U_E^{\mathfrak{dr}} \hookrightarrow G_E^{\mathfrak{dr}}$. Restricting Tapušković's coaction (1.12) directly in the algebraic de Rham basis yields
   $$\Delta_{\mathrm{Tap}}^{\mathrm{unip}}\!\left(I_G^{\mathfrak{m}}\right) = I_G^{\mathfrak{m}} \otimes 1 + 1^{\mathfrak{m}} \otimes \pi_U\!\left(I_{G, G\setminus e_3}^{\mathfrak{dr}}\right), \tag{3.10}$$
   whereas pulling Claasen et al.'s equivariant-gauge coaction (3.9) back to the undivided sunrise integral $I_G^{\mathfrak{m}} = (K_1^{\mathfrak{m}}\mathbb{L}^{\mathfrak{m}})(u_1^{\mathrm{Tap}})^{\mathfrak{m}} + (K_2^{\mathfrak{m}}\mathbb{L}^{\mathfrak{m}})(u_2^{\mathrm{Tap}})^{\mathfrak{m}}$ (treating the reductive periods $K_a^{\mathfrak{m}}\mathbb{L}^{\mathfrak{m}}$ as $U$-invariant constants in the motivic slot) gives
   $$\Delta_{\mathrm{Claasen}}^{\mathrm{pulled\text{-}back}}\!\left(I_G^{\mathfrak{m}}\right) = I_G^{\mathfrak{m}} \otimes 1 + \big(K_1^{\mathfrak{m}}\mathbb{L}^{\mathfrak{m}}\big) \otimes (u_1^{\mathrm{Tap}})^{\mathfrak{v}} + \big(K_2^{\mathfrak{m}}\mathbb{L}^{\mathfrak{m}}\big) \otimes (u_2^{\mathrm{Tap}})^{\mathfrak{v}}. \tag{3.11}$$
   The structural difference between (3.10) and (3.11) reflects the two canonical ways to split the semidirect product $G_E^{\mathfrak{dr}} = U_E^{\mathfrak{dr}} \rtimes G_E^{\mathrm{red}}$ (right-factorization $\mathcal{P}_E = \mathcal{P}_E^{\mathrm{ss}} \mathcal{P}_E^{\mathrm{u},\mathrm{right}}$ in Tapušković's algebraic de Rham frame vs. left-factorization $\mathcal{P}_E = \mathcal{P}_E^{\mathrm{u},\mathrm{left}} \mathcal{P}_E^{\mathrm{ss}}$ in Claasen et al.'s equivariant gauge and Part II of Tapušković via the relative completion $\pi_1^{\mathrm{rel}}(X_1(6), \vec{1}_{i\infty}, \tau)$):
   - In (3.10), the elliptic periods $2\pi i\,\omega_1, 2\pi i\,\omega_2$ remain inside the **right (de Rham)** slot via (1.18a), making $\mathrm{s}(I_{G, G\setminus e_3}^{\mathfrak{dr}})$ strictly $\Gamma_1(6)$-**invariant** (a single-valued function of $x$). However, (3.10) does **not** commute with differentiation acting purely in the right slot:
     $$\Big(\Delta_{\mathrm{Tap}}^{\mathrm{unip}}\circ\partial_x - (\mathrm{id}\otimes\partial_x)\circ\Delta_{\mathrm{Tap}}^{\mathrm{unip}}\Big)\!\left(I_G^{\mathfrak{m}}\right) = (\partial_x I_G^{\mathfrak{m}}) \otimes 1 = \left(-\frac{1}{x}I_G^{\mathfrak{m}} - \frac{3}{x}I_{G_{s(e_1)}}^{\mathfrak{m}}\right)\otimes 1 \neq 0,$$
     because quotienting out $G_E^{\mathrm{red}}$ kills the non-trivial Gauss–Manin connection on $H^1_{\mathrm{dR}}(\mathcal{E})(-1)$.
   - In (3.9) and (3.11), the equivariant gauge first trivializes the Gauss–Manin connection on $H^1_{\mathrm{dR}}(\mathcal{E})(-1)$ by multiplying by $P_{\mathrm{ell}}^{-1}$, moving the elliptic periods $2\pi i\,\omega_1, 2\pi i\,\omega_2$ into the **left (motivic)** slot. This restores exact differential compatibility $\Delta_{\mathrm{Claasen}}\circ\partial_\tau = (\mathrm{id}\otimes\partial_\tau)\circ\Delta_{\mathrm{Claasen}}$ (since the finite $D = 2$ equivariant connection is strictly lower-triangular and nilpotent!) while rendering the right-slot single-valued entries $u_a^{\mathrm{Tap}} - \overline{u_a^{\mathrm{Tap}}}$ $\Gamma_1(6)$-**equivariant** rather than invariant, in exact accordance with eq. (14) of Claasen et al. and Part II of Tapušković.
   - All three coactions ($\Delta_{\mathrm{Tap}}^{\mathrm{full}}$, $\Delta_{\mathrm{Tap}}^{\mathrm{unip}}$, and $\Delta_{\mathrm{Claasen}}$) satisfy exact coassociativity $(\Delta\otimes\mathrm{id})\Delta = (\mathrm{id}\otimes\Delta)\Delta$ and the counit axiom $(\mathrm{id}\otimes\epsilon)\Delta = \mathrm{id}$ (`verify_all.py`, Test 8).

### 3.4 Restoration of General Nonzero Mass $m \neq 1$

For general mass $m > 0$ and dimensional-regularization scale $\mu$, every master integral in the two-loop sunrise family carries the identical homogeneous scaling factor $(m^2/\mu^2)^{-2\varepsilon}$ (with rational mass powers $m^{-2}$ and $m^{-4}$ absorbed into the definition of dimensionless $x = p^2/m^2$ and $\psi_1$). Hence $\mathbf{P}^{\mathrm{sv}}(x, m^2, \varepsilon) = |m^2/\mu^2|^{-4\varepsilon}\,\mathbf{P}^{\mathrm{sv}}(\tau, \varepsilon)|_{m=\mu}$. Since $|m^2/\mu^2|^{-4\varepsilon} = 1 - 4\varepsilon\log|m^2/\mu^2| + O(\varepsilon^2) \to 1$ as $\varepsilon \to 0$, all $\log(m^2/\mu^2)$ dependence enters strictly at subleading orders ($\varepsilon^1$ of $J_0$, $\varepsilon^3$ of $J_{\mathrm{eqv},1}$, $\varepsilon^2$ of $J_{\mathrm{eqv},2}$) and **completely decouples** from the finite $D = 2$ sunrise coaction (`verify_all.py`, Test 5), matching Tapušković's strict $D = 2$ result where $m^2$ scales out rationally without $\log(m^2)$ terms.

---

## 4. Summary of Independent Symbolic and Numerical Verification

Every symbolic and numerical identity in this proof has been independently verified in `verify_all.py` (outputs archived verbatim in `verification_output.txt`), covering eight complete test suites at 45-digit precision:
1. Exact symbolic derivation of the $D = 2 - 2\varepsilon$ sunrise ODE (2.3), canonical cocycle $\widetilde{\mathbf{Z}}_\Gamma$, $\tau$-independent $\Gamma_1(6)$ representation $\mathbf{Z}_\Gamma(\varepsilon)$, reality $\overline{\mathbf{Z}_\Gamma(-\varepsilon)} = \mathbf{Z}_\Gamma(\varepsilon)$, and $\Gamma_1(6)$-equivariance of $\mathbf{A}_{\mathrm{eqv}}(\tau,\varepsilon)$.
2. Exact symbolic proof of $\Phi_2(j_{\mathrm{FP}}(x), j_{\mathrm{MC}}(x)) \equiv 0$ in $\mathbb{Q}(x)$, 45-digit verification of $j(\tau_{\mathrm{MC}}) = j_{\mathrm{MC}}(x)$ and $j(2\tau_{\mathrm{MC}}) = j_{\mathrm{FP}}(x)$, and direct cycle-integral verification of $\Lambda_{\mathrm{FP}} = \mathbb{Z}\psi_1 \oplus \mathbb{Z}(2\psi_2)$.
3. Direct 2D Feynman-parameter integration of $I_G = S_0(x)$ and $I_{G_{s(e_1)}} = -D_0(x)$ matched to 45 digits against the Eichler integral series and (1.1) at $x \in \{0, 1/4, -1/2\}$.
4. Direct verification of both $D = 2 - 2\varepsilon$ Baikov maximal-cut integrals against the exact ODE (2.3) at generic $\varepsilon = -0.05$, exact two-region $x \to 0$ asymptotics proving $\mathbf{M}^{\mathrm{mc}}(\varepsilon) = c_{\mathrm{mc}}(\varepsilon)\mathds{1}_2 + O(\varepsilon^3\zeta_3)$, finite-$x$ $O(\varepsilon)$ maximal-cut derivative verification, and verification of $M_{10}^{\mathrm{sv},(2)} = 2i\,\mathrm{Cl}_2(\pi/3)$.
5. Symbolic proof that $\lim_{\varepsilon\to 0}\mathbf{D}(\varepsilon)^{-1}\mathbf{P}^{\mathrm{sv}}(\tau,\varepsilon)\mathbf{D}(\varepsilon)$ is independent of all $O(\varepsilon)$ maximal-cut deformations ($f_2, f_4, \log 3, \zeta_3, \log(m^2/\mu^2)$).
6. 45-digit verification of the exact Legendre relation (1.9), unipotent dictionary (3.4), Master Conjugation Identity (3.8), explicit bridge formulas (1.18a)–(1.18b), and non-vanishing reductive $\mathrm{GL}_2$ discrepancy across five generic real and complex kinematic points ($x = -1/2,\, 1/4,\, 1/2,\, 1/4 + 3i/10,\, -1/3 + i/2$).
7. Direct verification of $\Gamma_1(6)$-equivariance of $\mathbf{P}^{\mathrm{sv}}$ on all four cusp generators ($T$, $\Gamma_0$, $\Gamma_{1/2}$, $\Gamma_{1/3}$) in the $2\pi i/\psi_1$ basis and explicit demonstration of the $(2\pi^2, 3\pi)$ equivariance breakdown in the un-rotated real $\pi/\psi_1$ basis.
8. Exact symbolic verification of coassociativity, counit, and differential-equation compatibility for $\Delta_{\mathrm{Tap}}^{\mathrm{full}}$, $\Delta_{\mathrm{Tap}}^{\mathrm{unip}}$ (including its explicit $\partial_x$ obstruction), and $\Delta_{\mathrm{Claasen}}$.

---

## References

1. E. Claasen, M. Doroudiani, C. Duhr, A. Kleinschmidt, F. Lippert, O. Schlotterer, and Y. Sohnle, *Feynman integrals, coactions and Lie-algebra representations*, arXiv:2611.26679 (2026), https://arxiv.org/abs/2611.26679.
2. M. Tapušković, *The cosmic Galois group, the sunrise Feynman integral, and the relative completion of $\Gamma_1(6)$*, Commun. Number Theory Phys. **18**(2), 261–326 (2024), https://ora.ox.ac.uk/objects/uuid%3Acd58dbd8-afac-4ccf-a44b-422dfbc3bf48/files/shm50tt65b (preprint: https://arxiv.org/abs/2303.17534).
3. L. Adams and S. Weinzierl, *The $\varepsilon$-form of the differential equations for Feynman integrals in the elliptic case*, Phys. Lett. B **781**, 270–278 (2018), https://arxiv.org/abs/1802.05020.
4. L. Adams and S. Weinzierl, *Feynman integrals and iterated integrals of modular forms*, Commun. Number Theory Phys. **12**, 193–251 (2018), https://arxiv.org/abs/1704.08895.

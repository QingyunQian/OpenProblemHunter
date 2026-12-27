# Complete Resolution of PC-14494: Soft-Symmetry Ward Identities for Self-Dual $\mathrm{AdS}_4$ Gravity Correlators

## 1. Executive Summary and Main Verdict

We completely settle **PC-14494** (`PC-014494`) by establishing (i) the exact algebraic relations among Lipstein–Nagy's radially deformed bracket/algebra (`arXiv:2304.07141`), Taylor–Zhu's $\mathcal{L}_\Lambda w_{1+\infty}$ (`arXiv:2312.00876`), Bittleston et al.'s Poincaré-patch twistorial algebra $\mathfrak{g}_P$ (`arXiv:2403.18011`), and the Strominger–Wei / Krishna wedge $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ (`arXiv:2603.26459`, `arXiv:2609.36764`); (ii) a **complete negative verdict** on realizing any of those three algebras on the all-multiplicity scalar Dirichlet correlators $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$ of Gomez–Lipinski Jusinskas–Lipstein–Lopez-Arcos (`arXiv:2610.32957`), via three exact, independent obstructions; (iii) a **complete positive classification** of the exact infinite-dimensional symmetry algebra $\mathfrak{g}_{\mathrm{pt}}$ that *is* realized on $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$, together with explicit all-multiplicity homogeneous and soft Ward identities (including an infinite tower at all soft orders $d \ge 0$ for $r \in \{0, 1, 2\}$ and their closed-form resummed finite-shift Ward identities); and (iv) the **exact boundary conditions and helicity-paired combinations** under which full $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ is realized.

### Summary of Main Theorems

1. **Theorem 1 (Exact Algebraic Classification of the Deformed $w_{1+\infty}$ Algebras — Section 2):**
   - **Lipstein–Nagy bracket $\{f,g\}_*$:** On $\{u - v \neq 0\}$ ($z > 0$), the map $\Phi(f) := (u - v)^{-2} f$ combined with radial inversion $\tilde u := -(u - v)^{-1}$ (fixing $v, w, \bar w$) is an **exact Lie algebra isomorphism** onto the **undeformed 2D flat Poisson bracket** $\{\cdot, \cdot\}_{(\tilde u, w)}$ parametrized by spectators $(v, \bar w)$, with infinite-dimensional center $\{(u-v)^2 c(v, \bar w)\}$. Lipstein–Nagy's mode bracket does not close on $\mathrm{span}\{w^p_m\}$ (due to the explicit $(u-v)^{-1}$ factor); its Lie closure $\mathfrak{g}_{\mathrm{LN}}$ embeds into $R \otimes \mathfrak{ham}(\mathbb{C}^*_{\tilde u} \times \mathbb{C}_w)$, which admits **no nonzero Lie homomorphism from $\mathfrak{so}(5,\mathbb{C}) \cong \mathfrak{sp}(4,\mathbb{C})$** (because $\mathfrak{sp}(4,\mathbb{C})$ has no proper subalgebra of codimension $\le 2$). Consequently, $\mathfrak{g}_{\mathrm{LN}}$ is **not isomorphic** to either Taylor–Zhu's $\mathcal{L}_\Lambda w_{1+\infty}$ or Bittleston et al.'s $\mathfrak{g}_P$.
   - **Bittleston Poincaré-patch algebra $\mathfrak{g}_P$ vs. Strominger–Wei / Krishna wedge $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$:** For every $\Lambda \neq 0$, these two Lie algebras are **isomorphic** (and independent of $\Lambda \neq 0$ up to rescaling) via the explicit Darboux coordinate swap $(\mu^0, \mu^1, \lambda_0, \lambda_1) = (x_1, y_1, -x_2, -\Lambda^{-1} y_2)$: both realize the degree-$2$ Hamiltonian Poisson algebra on a **Lagrangian** $\mathbb{C}^2 \times (\mathbb{C}^*)^2$.
   - **Taylor–Zhu $\mathcal{L}_\Lambda w_{1+\infty}$ ($\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$, ball model) vs. $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$:** Although both embed into the full Laurent completion $\widehat{\mathcal{L}}_\Lambda w_{1+\infty} = \mathfrak{ham}_\Lambda((\mathbb{C}^*)^4)$ (where they become isomorphic under the same $\mathrm{SL}(4,\mathbb{C})$ swap), on their respective regularity domains they are **provably non-isomorphic**: the span of all locally $\mathrm{ad}$-nilpotent elements of $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$ is **3-dimensional** ($\mathfrak{sl}_2 = \mathrm{span}\{w^2_{m,0}\}$), whereas $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ contains the **infinite-dimensional abelian subalgebra** $\mathcal{F}_0 = \mathrm{span}\{\hat w^1_{0,a} : a \in \mathbb{Z}\}$ (equivalently the ANEC modes $\mathcal{E}_k$) consisting entirely of locally $\mathrm{ad}$-nilpotent elements. Both have trivial center ($Z = 0$), distinguishing them from flat-space $Lw_{1+\infty} = \mathfrak{g}_{\mathrm{TZ}}(0)$ ($\dim Z = \infty$).

2. **Theorem 2 (Exact Curved Twistor Lax Pair and Complete Lie Point Symmetry Algebra $\mathfrak{g}_{\mathrm{pt}}$ — Sections 3–4):**
   - The bulk scalar self-dual $\mathrm{AdS}_4$ equation of `arXiv:2610.32957`,
     $$\Box_{\mathbb{R}^4}\phi = \frac{u-v}{2}\big(\phi_{ww}\phi_{uu} - \phi_{uw}^2\big) + \big(\phi_w\phi_{uw} - \phi_u\phi_{ww}\big),$$
     is equivalent to the zero-curvature condition $[V_1, V_2] = 0$ of an explicit curved twistor Lax pair (Section 3.2) preserving the Poincaré contact 1-form $\tau_\Lambda|_{L_x} = 2z\langle d\lambda\,\lambda\rangle$.
   - The **complete** algebra of Lie point symmetries $\delta\phi = \xi^a \partial_a \phi + W\phi + F$ of this PDE is the infinite-dimensional Lie algebra $\mathfrak{g}_{\mathrm{pt}} = \{(X(\bar w), Y(v, \bar w), Z(v, \bar w), f_0(v, \bar w))\}$ with $X \in \mathfrak{sl}_2(\mathbb{C})$ and arbitrary $Y, Z, f_0$ depending on $(v, \bar w)$, where $F$ is at most quadratic in $(u, w)$ and every generator satisfies $(\xi^u - \xi^v)|_{z=0} = 2z Y_v|_{z=0} = 0$ (automatic tangency to the conformal boundary $z = 0$) and has **zero linearized Weyl curvature** ($C^{(1)}_{abcd}[h(F)] \equiv 0$, i.e. pure residual light-cone diffeomorphisms modulo the Hertz-potential kernel $I_0 = \{f_0\}$).
   - Via the exact Dirichlet-to-Neumann identity $\mathcal{M}(1^+, \dots, N^+, (N+1)^-) = \partial_z \Phi_{1\dots N}(0)$, **every** generator of $\mathfrak{g}_{\mathrm{pt}}$ induces an exact **all-multiplicity** Ward identity on the `arXiv:2610.32957` correlators:
     - **Homogeneous sector ($F = 0$):** Precisely the **7-dimensional maximal parabolic** $\mathfrak{p}_7 = \mathrm{span}\{P_t, P_w, P_{\bar w}, D, J_{xy}, R_-, K_w\} \subset \mathfrak{so}(5, \mathbb{C})$ (the stabilizer of the light-cone gauge hyperplane $\{\lambda_0 = 0\} \subset \mathbb{PT}$).
     - **Inhomogeneous soft tower ($F \neq 0$, all $N \ge 2$, all soft orders $d \ge 0$):** Parametrizing the soft leg by $k_{su} = \frac{i}{2}\omega_s$, $k_{sw} = \frac{1}{2}\omega_s z_s$, $k_{s\bar w} = \frac{1}{2}\omega_s \bar z_s$, $k_{sv} = -\frac{i}{2}\omega_s z_s \bar z_s$, the $\omega_s^d \bar z_s^{d-r}$ coefficients satisfy exact linear differential Ward identities for **$r = 0$** (exact vanishing for all $d \ge 0$), **$r = 1$** (all $d \ge 1$, fixing and generalizing Chowdhury et al. `arXiv:2411.04172` whose naive external-leg $\partial_{E_a}$ formula breaks at $5$ points due to internal lines), and **$r = 2$** (all $d \ge 2$, yielding the exact subleading $\mathcal{O}(\varepsilon^2)$ soft graviton Ward identity), together with closed-form **resummed finite-shift Ward identities** in the limit $\omega_s \to 0$ with $\eta = \omega_s \bar z_s$ fixed.

3. **Theorem 3 (Three Exact Obstructions to Realizing Full $\mathcal{L}_\Lambda w_{1+\infty}$, $\mathfrak{g}_P$, or $\mathfrak{g}_{\mathrm{LN}}$ on $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$ — Section 5):**
   - **No** deformed $w_{1+\infty}$ algebra among $\{\mathfrak{g}_{\mathrm{LN}}, \mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0), \mathfrak{g}_P\}$ is realized on the scalar Dirichlet correlators of `arXiv:2610.32957`:
     1. **Obstruction 1 ($\mathrm{SO}(3)$ / $\mathfrak{so}(5, \mathbb{C})$ breaking even at 3 points):** The 3D boundary rotation $L_+ = 2 k_{\bar w}\partial_{k_t} - k_t\partial_{k_w} \in \mathfrak{so}(3) \subset \mathfrak{so}(5,\mathbb{C})$ fails on $\mathcal{M}_3(1^+, 2^+, 3^-)$ — and **no** single-leg multiplicative dressing $g_1(\vec k_1) g_2(\vec k_2) g_3(\vec k_3)$ (including any spinor-helicity or Neumann rescaling) can restore $L_+$-invariance, proved explicitly via the exact symbolic mixed-derivative obstruction $\left.\partial_a \partial_b (L_+\mathcal{M}_3/\mathcal{M}_3)\right|_{b=a, E_3=2} = \frac{3a^3-2a^2-11a-10}{2(3a+2)^3} \neq \mathrm{const}$. Light-cone gauge + scalar Dirichlet boundary conditions break $\mathfrak{so}(5,\mathbb{C})$ down to $\mathfrak{p}_7$.
     2. **Obstruction 2 (Termination of local linear symmetries at $r = 2$ / higher-spin $r \ge 3$ obstruction):** The complete point-symmetry algebra $\mathfrak{g}_{\mathrm{pt}}$ has a 2-step nilpotent ideal $I_1 = \{Z, f_0\}$, an abelian ideal $I_0 = \{f_0\}$, no $\mathfrak{so}(5,\mathbb{C})$ subalgebra, and zero linearized Weyl curvature. At $r \ge 3$ ($\mathcal{O}(\omega_s^3 \bar z_s^0)$ and higher spins $p \ge 5/2$, with nonzero Weyl curvature turning on at $r \ge 4$), bulk integrability from $[V_1, V_2] = 0$ produces nonlinear ($\mathcal{O}(\phi^2)$) and nonlocal ($\partial^{-1}, \partial_\zeta$) variations that fail to stay tangential to $z = 0$ and mix the Dirichlet source $J = \phi|_{z=0}$ with the Neumann response $\Pi[J] = \partial_z\phi|_{z=0}$.
     3. **Obstruction 3 (Incompatibility of standard metric Dirichlet boundary conditions with pure self-duality):** In physical $\mathrm{AdS}_4$ gravity, metric Dirichlet conditions $\delta g_{(0)ij} = 0$ force vanishing linearized magnetic Weyl tensor $\mathcal{B}_{ij} = 0$; on a purely self-dual configuration ($C^{(-)} = 0$), $\mathcal{B}^{(+)}_{ij} = \pm i\mathcal{E}^{(+)}_{ij}$ then forces $C^{(+)}|_{z=0} = 0$ and hence $C^{(+)} \equiv 0$. The scalar Dirichlet condition $\Phi_P(0) = 0$ of `arXiv:2610.32957` avoids triviality precisely because it is **not** a metric Dirichlet condition: it yields a non-vanishing, non-$\mathrm{SO}(3)$-covariant boundary metric fluctuation $h_{\bar w\bar w}|_{z=0} = -2\partial_z\Phi_P(0) = -2\mathcal{M} \neq 0$.

4. **Theorem 4 (Exact Boundary Conditions and Helicity-Paired Realizations of $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ — Section 6):**
   - Full $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ (and *not* Taylor–Zhu's ball algebra $\mathfrak{g}_{\mathrm{TZ}}$) is realized under exactly two consistent boundary prescriptions:
     1. **Purely self-dual bulk with chiral boundary conditions** $C^{(-)}|_{z=0} = 0$ (equivalently $\mathcal{B}_{ij} = \pm i \mathcal{E}_{ij}$, fluctuating self-dual boundary metric/Cotton tensor, realized covariantly via the twistor Poisson-BF action on Legendrian boundary lines $\tau_\Lambda|_{L_x} = 0$ with $G = 0$ near $\lambda_0 = 0, \lambda_1 = 0$);
     2. **Full parity-invariant bulk with standard metric Dirichlet boundary conditions** $\delta g_{(0)ij} = 0 \implies \mathcal{B}_{ij} = 0$, realized on the $\mathfrak{so}(5,\mathbb{C})$-covariant **helicity-paired modes** $W^p_{\bar m, m} = w^p_{\bar m, m} + \Lambda^{3-2p}\bar w^{3-p}_{\bar m, m}$ in the wedge $\bar m + p \ge 1, m - p \ge -2$ (`arXiv:2609.36764`, dual to the $\mathrm{CFT}_3$ light-ray realization of `arXiv:2603.26459`).

---

## 2. Exact Algebraic Relations Among the Deformed $w_{1+\infty}$ Algebras

### 2.1 Conventions for the Four Algebras

1. **Lipstein–Nagy radially deformed bracket** (`arXiv:2304.07141`, eqs. (20)–(23), (38)): On Euclidean Poincaré $\mathrm{AdS}_4$ with light-cone coordinates $u = i t + z$, $v = i t - z$ ($u - v = 2 z > 0$), $w = x + i y$, $\bar w = x - i y$, the flat 2D Poisson bracket and its radial deformation are
   $$\{f, g\} := \partial_w f\,\partial_u g - \partial_u f\,\partial_w g, \qquad \{f, g\}_* := \{f, g\} + \frac{2}{u - v}\big(f\,\partial_w g - g\,\partial_w f\big).$$
   On the soft plane-wave polynomial modes $w^p_m := \frac{1}{2}(u + \rho \bar w)^{p-1+m}(w + \rho v)^{p-1-m}$ ($p \in \frac{1}{2}\mathbb{Z}_{\ge 1}$, $1-p \le m \le p-1$),
   $$\{w^p_m, w^q_n\}_* = \big(n(p-1) - m(q-1)\big) w^{p+q-2}_{m+n} + \frac{m + q - p - n}{u - v}\,w^{p+q-3/2}_{m+n+1/2}. \tag{2.1}$$

2. **Full Laurent algebra $\widehat{\mathcal{L}}_\Lambda w_{1+\infty}$ and its two domains ($\mathfrak{g}_{\mathrm{TZ}}$ vs. $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$):** Introduce four homogeneous twistor variables $(x_1, x_2, y_1, y_2) \in (\mathbb{C}^*)^4$ with canonical $\Lambda$-deformed Poisson bracket
   $$\{f, g\}_{\mathrm{ball}} := \left(\partial_{x_1} f\,\partial_{x_2} g - \partial_{x_2} f\,\partial_{x_1} g\right) + \Lambda\left(\partial_{y_1} f\,\partial_{y_2} g - \partial_{y_2} f\,\partial_{y_1} g\right), \tag{2.2}$$
   and degree-$2$ Laurent monomials
   $$w^p_{\bar m, m} := \frac{1}{2}\, x_1^{A}\, x_2^{B}\, y_1^{C}\, y_2^{D}, \qquad A = p+\bar m-1,\quad B = p-\bar m-1,\quad C = 2-p+m,\quad D = 2-p-m, \tag{2.3}$$
   where $A + B + C + D = 2$ and $p \in \frac{1}{2}\mathbb{Z}$, $p \pm \bar m, p \pm m \in \mathbb{Z}$. Direct differentiation gives the Taylor–Zhu / Bittleston ball-model commutation relations (`arXiv:2312.00876` eq. (20), `arXiv:2403.18011` eq. (3.4)):
   $$\{w^p_{\bar m, m}, w^q_{\bar n, n}\}_{\mathrm{ball}} = \big(\bar m(q-1) - \bar n(p-1)\big) w^{p+q-2}_{\bar m+\bar n, m+n} - \Lambda\big(m(q-2) - n(p-2)\big) w^{p+q-1}_{\bar m+\bar n, m+n}. \tag{2.4}$$
   Two distinct closed subalgebras arise by imposing regularity on two different $\mathbb{C}^2 \times (\mathbb{C}^*)^2$ subsets:
   - **Taylor–Zhu / Bittleston ball algebra $\mathfrak{g}_{\mathrm{TZ}}(\Lambda)$** (symplectic split, regular in $x_1, x_2$):
     $$A \ge 0,\quad B \ge 0,\quad C, D \in \mathbb{Z} \quad\Longleftrightarrow\quad p \in \tfrac{1}{2}\mathbb{Z}_{\ge 1},\quad 1-p \le \bar m \le p-1,\quad m \in \mathbb{Z} + p.$$
   - **Strominger–Wei / Krishna wedge $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$** (Lagrangian split, regular in $x_1, y_1$):
     $$A \ge 0,\quad C \ge 0,\quad B, D \in \mathbb{Z} \quad\Longleftrightarrow\quad p \in \tfrac{1}{2}\mathbb{Z},\quad \bar m + p \ge 1,\quad m - p \ge -2.$$

3. **Bittleston et al.'s Poincaré-patch algebra $\mathfrak{g}_P$** (`arXiv:2403.18011`, eqs. (2.21), (3.11)–(3.12)): On $(\mu^0, \mu^1, \lambda_0, \lambda_1) \in \mathbb{C}^2 \times (\mathbb{C}^*)^2$ with Poincaré infinity-twistor bracket
   $$\{f, g\}_P := \left(\partial_{\lambda_0} f\,\partial_{\mu^0} g - \partial_{\mu^0} f\,\partial_{\lambda_0} g\right) + \left(\partial_{\lambda_1} f\,\partial_{\mu^1} g - \partial_{\mu^1} f\,\partial_{\lambda_1} g\right), \tag{2.5}$$
   and basis $\hat w^{p'}_{\bar m', m'} := (\mu^0)^{A'} (\mu^1)^{B'} \lambda_0^{C'} \lambda_1^{D'}$ with $A' = p'+\bar m'-1 \ge 0$, $B' = p'-\bar m'-1 \ge 0$, $C' = 2-p'+m' \in \mathbb{Z}$, $D' = 2-p'-m' \in \mathbb{Z}$ ($A'+B'+C'+D'=2$):
   $$\begin{aligned}
   \{\hat w^{p'}_{\bar m', m'}, \hat w^{q'}_{\bar n', n'}\}_P &= \big((p'+\bar m'-1)(q'-n'-2) - (q'+\bar n'-1)(p'-m'-2)\big)\hat w^{p'+q'-3/2}_{\bar m'+\bar n'-1/2, m'+n'-1/2} \\
   &\quad + \big((p'-\bar m'-1)(q'+n'-2) - (q'-\bar n'-1)(p'+m'-2)\big)\hat w^{p'+q'-3/2}_{\bar m'+\bar n'+1/2, m'+n'+1/2}.
   \end{aligned} \tag{2.6}$$

---

### 2.2 Exact Isomorphism of Lipstein–Nagy's $\{f,g\}_*$ to the Undeformed 2D Poisson Bracket and Non-Isomorphism with $\mathfrak{g}_{\mathrm{TZ}}$ and $\mathfrak{g}_P$

**Proposition 2.1 (Exact Linearization of $\{f,g\}_*$).** *On the domain $U = \{(u,v,w,\bar w) : u - v \neq 0\}$, define the linear bijection $\Phi(f) := (u-v)^{-2} f$ and the coordinate diffeomorphism $(u,v,w,\bar w) \mapsto (\tilde u, v, w, \bar w)$ with $\tilde u := -(u-v)^{-1}$ (so $\partial_{\tilde u} = (u-v)^2 \partial_u$). Then for all smooth $f, g$ on $U$,*
$$\Phi\big(\{f, g\}_*\big) = \partial_w \Phi(f)\,\partial_{\tilde u}\Phi(g) - \partial_{\tilde u}\Phi(f)\,\partial_w \Phi(g) \equiv \{\Phi(f), \Phi(g)\}_{(\tilde u, w)}. \tag{2.7}$$
*In particular, the center of $(C^\infty(U), \{\cdot,\cdot\}_*)$ is the infinite-dimensional subspace $\{(u-v)^2 c(v, \bar w)\}$.*

*Proof.* Using $\partial_w((u-v)^{-2} f) = (u-v)^{-2}\partial_w f$ and $\partial_u((u-v)^{-2} g) = (u-v)^{-2}\partial_u g - 2(u-v)^{-3} g$, we compute directly:
$$(u-v)^2 \big\{\Phi(f), \Phi(g)\big\}_{(u,w)} = (u-v)^{-2}\left(\partial_w f\,\partial_u g - \partial_u f\,\partial_w g + \frac{2}{u-v}(f\partial_w g - g\partial_w f)\right) = \Phi\big(\{f,g\}_*\big).$$
Since $\partial_{\tilde u} = (u-v)^2 \partial_u$ at fixed $(v, w, \bar w)$, the left-hand side equals $\{\Phi(f), \Phi(g)\}_{(\tilde u, w)}$. A function lies in the center iff $\Phi(f)$ is independent of $(\tilde u, w)$, i.e., $f = (u-v)^2 c(v, \bar w)$. $\square$

**Proposition 2.2 (Non-Closure and $\mathfrak{sp}(4,\mathbb{C})$ Obstruction for $\mathfrak{g}_{\mathrm{LN}}$).** *The Lipstein–Nagy mode bracket (2.1) does not close on $\mathrm{span}\{w^p_m\}$. Its Lie closure $\mathfrak{g}_{\mathrm{LN}}$ (at fixed or varying spectator parameters $v, \bar w, \rho$, with polynomial/Laurent dependence in a commutative ring $R$) embeds via $\Phi$ into $R \otimes_{\mathbb{C}} \mathfrak{ham}(\mathbb{C}^*_{\tilde u} \times \mathbb{C}_w)$. No nonzero Lie algebra homomorphism $\varphi: \mathfrak{sp}(4, \mathbb{C}) \to R \otimes_{\mathbb{C}} \mathfrak{ham}(\mathbb{C}^*_{\tilde u} \times \mathbb{C}_w)$ exists. Consequently, $\mathfrak{g}_{\mathrm{LN}}$ is not isomorphic to $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$ or $\mathfrak{g}_P$.*

*Proof.* Under $\Phi$, $w^p_m = \frac{1}{2}(u + \rho\bar w)^{p-1+m}(w + \rho v)^{p-1-m}$ maps to $\frac{1}{2}\tilde u^2(c - \tilde u^{-1})^{p-1+m}\eta^{p-1-m}$ where $c = v + \rho\bar w$ and $\eta = w + \rho v$. Already at $c = 0$, $\Phi(w^2_{-1}) = \frac{1}{2}\tilde u^2 \eta^2$ and $\Phi(w^{3/2}_{-1/2}) = \frac{1}{2}\tilde u^2 \eta$ bracket to $\frac{1}{2}\tilde u^3 \eta^2$, generating arbitrarily high positive powers of $\tilde u = -(u-v)^{-1}$ outside $\mathrm{span}\{w^p_m\}$ while remaining inside $R \otimes \mathfrak{ham}(\mathbb{C}^*_{\tilde u} \times \mathbb{C}_w)$ (Laurent in $\tilde u$, polynomial in $\eta$).

Now suppose $\varphi: \mathfrak{sp}(4, \mathbb{C}) \to R \otimes_{\mathbb{C}} \mathfrak{ham}(\Sigma)$ is a Lie homomorphism, where $\Sigma = \mathbb{C}^* \times \mathbb{C}$ is a smooth connected 2D complex symplectic manifold. By specializing $R$ at a maximal ideal (or evaluating at a generic spectator point) where $\varphi$ does not vanish, we obtain a nonzero Lie homomorphism $\bar\varphi: \mathfrak{sp}(4,\mathbb{C}) \to \mathfrak{ham}(\Sigma)$. Since $\mathfrak{sp}(4,\mathbb{C})$ is simple and the map $h \mapsto X_h \in \mathrm{Vect}(\Sigma)$ has abelian (constant) kernel $\mathbb{C}$, the composition $\psi: \mathfrak{sp}(4, \mathbb{C}) \to \mathrm{Vect}(\Sigma)$ is injective. Choose a point $p \in \Sigma$ where $\psi(\mathfrak{sp}(4,\mathbb{C}))|_p \neq 0$. The stabilizer $\mathfrak{s}_p := \{x \in \mathfrak{sp}(4,\mathbb{C}) : \psi(x)_p = 0\}$ is a proper Lie subalgebra of $\mathfrak{sp}(4, \mathbb{C})$ of codimension $\dim(\psi(\mathfrak{sp}(4,\mathbb{C}))|_p) \le \dim_{\mathbb{C}} T_p \Sigma = 2$, hence $\dim \mathfrak{s}_p \ge 8$.

However, $\mathfrak{sp}(4, \mathbb{C})$ (dimension $10$, rank $2$, root system $C_2$) has **no proper subalgebra of dimension $\ge 8$**: by the Morozov–Borel–Karpelevič classification of maximal proper subalgebras of complex simple Lie algebras, every maximal proper subalgebra of $\mathfrak{sp}(4,\mathbb{C})$ is either parabolic (the two maximal parabolics of $C_2$ have Levi factors $\mathfrak{gl}_2$, each of dimension $4$ plus a 3-dimensional nilradical, so dimension $7$ and codimension $3$) or reductive/regular ($\mathfrak{sl}_2 \oplus \mathfrak{sl}_2$ of dimension $6$, or principal $\mathfrak{sl}_2$ of dimension $3$). Every proper subalgebra therefore has codimension $\ge 3$, a contradiction. Thus $\varphi \equiv 0$. Since both $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$ and $\mathfrak{g}_P$ contain $\mathfrak{sp}(4,\mathbb{C}) \cong \mathfrak{so}(5,\mathbb{C})$ as their degree-$2$ polynomial subalgebra, $\mathfrak{g}_{\mathrm{LN}}$ cannot be isomorphic to either. $\square$

---

### 2.3 Exact Isomorphism $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ and Non-Isomorphism $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0) \not\cong \mathfrak{g}_P$

**Proposition 2.3 (Exact Darboux-Swap Isomorphism $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty}) \cong \mathfrak{g}_P$).** *For every $\Lambda \neq 0$, the linear substitution*
$$(x_1, x_2, y_1, y_2) = (\mu^0, -\lambda_0, \mu^1, -\Lambda\lambda_1) \tag{2.8}$$
*induces an exact Lie algebra isomorphism $\Psi_\Lambda: \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty}) \xrightarrow{\;\cong\;} \mathfrak{g}_P$, acting on basis monomials by*
$$\Psi_\Lambda(w^p_{\bar m, m}) = \frac{1}{2}(-1)^{B+D}\Lambda^D\,\hat w^{p'}_{\bar m', m'}, \qquad (p', \bar m', m') = \left(\frac{3+\bar m+m}{2},\; p - \frac{3}{2} + \frac{\bar m - m}{2},\; p - \frac{3}{2} - \frac{\bar m - m}{2}\right), \tag{2.9}$$
*where $B = p - \bar m - 1$ and $D = 2 - p - m$. In particular, $\mathfrak{g}_P$ and $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ are independent of $\Lambda \neq 0$ up to isomorphism (matching Strominger–Wei `arXiv:2603.26459` Appendix B at $\Lambda = -1$).*

*Proof.* Under (2.8), $\{\lambda_0, \mu^0\}_{\mathrm{ball}} = \{-x_2, x_1\}_{\mathrm{ball}} = +1$ and $\{\lambda_1, \mu^1\}_{\mathrm{ball}} = \{-\Lambda^{-1} y_2, y_1\}_{\mathrm{ball}} = +1$, while all other coordinate brackets vanish, so $\{\cdot,\cdot\}_{\mathrm{ball}}$ pulls back identically to $\{\cdot,\cdot\}_P$. On exponents, $(A, B, C, D) \mapsto (A', B', C', D') = (A, C, B, D)$, which maps the Strominger–Wei/Krishna wedge domain $\{A \ge 0, C \ge 0, B, D \in \mathbb{Z}\}$ bijectively onto Bittleston et al.'s Poincaré-patch domain $\{A' \ge 0, B' \ge 0, C', D' \in \mathbb{Z}\}$, yielding (2.9). $\square$

**Theorem 2.4 (Intrinsic Non-Isomorphism $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0) \not\cong \mathfrak{g}_P$).** *Let $\mathcal{N}_{\mathrm{loc}}(\mathfrak{g}) := \{X \in \mathfrak{g} : \forall\, Y \in \mathfrak{g},\; \exists\, k \ge 1 \text{ with } (\mathrm{ad}\, X)^k(Y) = 0\}$ be the set of locally $\mathrm{ad}$-nilpotent elements of a Lie algebra $\mathfrak{g}$. For every $\Lambda \neq 0$:*
1. *In $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$, the subspace $\mathcal{F}_0 := \mathrm{span}\{\hat w^1_{0,a} : a \in \mathbb{Z}\}$ (equivalently the ANEC modes $\mathcal{E}_k = -i^k w^{(3+k)/2}_{-(k+1)/2,(k-1)/2}$) is an **infinite-dimensional abelian subalgebra** contained in $\mathcal{N}_{\mathrm{loc}}(\mathfrak{g}_P)$, so $\dim \mathrm{span}(\mathcal{N}_{\mathrm{loc}}(\mathfrak{g}_P)) = \infty$.*
2. *In $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$, every locally $\mathrm{ad}$-nilpotent element lies in the 3-dimensional subalgebra $\mathfrak{sl}_2 = \mathrm{span}\{w^2_{-1,0}, w^2_{0,0}, w^2_{1,0}\}$; hence $\dim \mathrm{span}(\mathcal{N}_{\mathrm{loc}}(\mathfrak{g}_{\mathrm{TZ}}(\Lambda))) = 3$.*
3. *Both $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$ and $\mathfrak{g}_P$ have trivial center ($Z = 0$), whereas $Z(\mathfrak{g}_{\mathrm{TZ}}(0)) = \mathrm{span}\{w^1_{0,a} : a \in \mathbb{Z}\}$ is infinite-dimensional.*

*Consequently, $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$, $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$, and flat-space $Lw_{1+\infty} = \mathfrak{g}_{\mathrm{TZ}}(0)$ are pairwise non-isomorphic Lie algebras.*

*Proof.*
(1) In $\mathfrak{g}_P$, grade basis monomials by their total $\mu$-degree $k := A' + B' = 2p' - 2 \in \mathbb{Z}_{\ge 0}$, so $\mathfrak{g}_P = \bigoplus_{k=0}^\infty \mathcal{F}_k$. Since every term in $\{\cdot,\cdot\}_P$ differentiates one $\mu^\alpha$ and one $\lambda_\alpha$, $[\mathcal{F}_j, \mathcal{F}_k] \subseteq \mathcal{F}_{j+k-1}$. Hence $[\mathcal{F}_0, \mathcal{F}_0] = 0$, and for any $X \in \mathcal{F}_0$ and $Y \in \mathcal{F}_k$, $(\mathrm{ad}\, X)^{k+1}(Y) \in \mathcal{F}_{-1} = \{0\}$. Thus $\mathcal{F}_0 \subset \mathcal{N}_{\mathrm{loc}}(\mathfrak{g}_P)$ is infinite-dimensional abelian.

(2) Let $X = \sum c_{p,\bar m, a}\, w^p_{\bar m, a} \in \mathfrak{g}_{\mathrm{TZ}}(\Lambda)$ ($\Lambda \neq 0$) be nonzero and locally $\mathrm{ad}$-nilpotent. Let $p_{\max} := \max\{p : \exists\,\bar m, a,\; c_{p,\bar m, a} \neq 0\} \ge 1$.
- **Case A ($p_{\max} > 1$, $p_{\max} \neq 2$):** Among nonzero terms at $p = p_{\max}$, let $a_*$ be maximal if any term has $a > 0$, minimal if any has $a < 0$, or $0$ if all have $a = 0$; let $\bar m_*$ be maximal among terms with $(p_{\max}, a_*)$. Apply $(\mathrm{ad}\, X)^k$ to $Y = w^q_{0, b}$. Since $p_{\max} - 1 \ge \frac{1}{2} > 0$, the $-\Lambda$ channel strictly dominates the flat channel in $p$-degree ($p_{\max} + q - 1 > p_{\max} + q - 2$). At step $j \ge 0$, the extreme lexicographic corner $(q_j, b_j, \bar n_j) = (q + j(p_{\max}-1), b + j a_*, j \bar m_*)$ receives a unique contribution with factor
  $$-\Lambda\big(a_*(q_j - 2) - b_j(p_{\max} - 2)\big) = -\Lambda\big(a_*(q - 2) - b(p_{\max} - 2) + j a_*\big). \tag{2.10}$$
  Choose $(q, b) = (3, 0)$ if $a_* \neq 0$ (giving $-\Lambda(j+1)a_* \neq 0$ for all $j \ge 0$), or $(q, b) = (3, 1)$ if $a_* = 0$ (giving $+\Lambda(p_{\max}-2) \neq 0$ for all $j \ge 0$). In both subcases $(\mathrm{ad}\, X)^k(Y) \neq 0$ for all $k \ge 1$, contradiction.
- **Case B ($p_{\max} = 2$ with some term at $p = 2$ having $a \neq 0$):** Choose extreme $a_* \neq 0$ at $p = 2$ and act on $Y = w^3_{0,0}$; by (2.10), the step-$j$ factor at the extreme corner is $-\Lambda(j+1)a_* \neq 0$ for all $j \ge 0$, contradiction.
- **Case C ($p_{\max} = 2$ with all $p = 2$ terms having $a = 0$, or $p_{\max} = 1$):** Decompose $X = X^{(2)} + X^{(3/2)} + X^{(1)}$ with $X^{(2)} \in \mathfrak{sl}_2 = \mathrm{span}\{w^2_{-1,0}, w^2_{0,0}, w^2_{1,0}\}$ and $X^{(1)} \in \mathrm{Witt} = \mathrm{span}\{w^1_{0,a} : a \in \mathbb{Z}\}$. Both $\mathrm{ad}(X^{(2)})$ and $\mathrm{ad}(X^{(1)})$ preserve $p$-degree, whereas the $-\Lambda$ term of $\mathrm{ad}(X^{(3/2)})$ raises $p$-degree by $+\frac{1}{2}$. If $X^{(3/2)} \neq 0$, acting on $w^3_{0,0}$ (when $a_* \neq 0$) or $w^3_{0,1}$ (when $a_* = 0$) produces a strictly increasing top $p$-level $3 + j/2$ with nonzero factor $-\Lambda(j+1)a_*$ or $-\frac{1}{2}\Lambda$ at every step $j \ge 0$, contradiction. Thus $X^{(3/2)} = 0$, so $X = X^{(2)} + X^{(1)}$. Since $[\mathfrak{sl}_2, \mathrm{Witt}] = 0$, acting on $Y = w^1_{0,b}$ gives $(\mathrm{ad}\, X)^k(w^1_{0,b}) = (\mathrm{ad}\, X^{(1)})^k(w^1_{0,b})$. If $X^{(1)} \neq 0$ with extreme index $a_*$: if $a_* > 0$, choose $b = 2a_* + 1$ so step-$j$ coefficient $\Lambda(a_* - (b + j a_*)) = -\Lambda((j+1)a_* + 1) < 0$ for all $j \ge 0$; if $a_* < 0$, choose $b = 2a_* - 1$ symmetrically; if $a_* = 0$, $X^{(1)} = c w^1_{0,0}$ acts on $w^1_{0,1}$ with eigenvalue $-\Lambda c \neq 0$. Thus $X^{(1)} = 0$, leaving $X = X^{(2)} \in \mathfrak{sl}_2$.

Conversely, the nilpotent elements $w^2_{\pm 1, 0}$ of $\mathfrak{sl}_2$ are locally $\mathrm{ad}$-nilpotent (acting on $x_1^A x_2^B y_1^C y_2^D$ by lowering $B$ or $A$, both $\ge 0$), and their span under $\mathrm{SL}_2$ conjugation is the 3-dimensional space $\mathfrak{sl}_2$.

(3) Trivial center for $\Lambda \neq 0$: in $\mathfrak{g}_{\mathrm{TZ}}(\Lambda)$ (resp. $\mathfrak{g}_P$), the Cartan elements $w^2_{0,0}, \Lambda^{-1} w^1_{0,0}$ force any central element to have $\bar m = m = 0$; commuting with $w^1_{0,1}$ and $w^{3/2}_{1/2,1/2}$ then forces all coefficients to vanish. At $\Lambda = 0$, $[w^1_{0,a}, w^q_{\bar n, b}]_{\Lambda=0} = 0$ identically for all $a \in \mathbb{Z}$. $\square$

---

## 3. The `arXiv:2610.32957` Correlators, Dirichlet-to-Neumann Functional, and Exact Curved Lax Pair

### 3.1 Scalar SDG Equation and Exact Dirichlet-to-Neumann Identity

In `arXiv:2610.32957` (Sec. 4), after setting $\phi := \frac{\varphi}{2(u-v)}$ (so $\varphi = 2(u-v)\phi = 4z\phi$), the bulk self-dual $\mathrm{AdS}_4$ gravity equation reads
$$\mathcal{E}[\phi] := \Box_{\mathbb{R}^4}\phi - \frac{u-v}{2}\big(\phi_{ww}\phi_{uu} - \phi_{uw}^2\big) - \big(\phi_w\phi_{uw} - \phi_u\phi_{ww}\big) = 0, \tag{3.1}$$
where $\Box_{\mathbb{R}^4} = \partial_t^2 + \partial_x^2 + \partial_y^2 + \partial_z^2 = 4(-\partial_u\partial_v + \partial_w\partial_{\bar w})$, and the metric perturbation in light-cone gauge $h_{u\mu} = h_{w\mu} = 0$ is (`arXiv:2304.07141` eq. (A.3)):
$$ds^2 = \frac{4}{(u-v)^2}\big(dw\,d\bar w - du\,dv + h_{vv}\,dv^2 + 2 h_{v\bar w}\,dv\,d\bar w + h_{\bar w\bar w}\,d\bar w^2\big),$$
with
$$h_{vv} = 2(u-v)\phi_{ww},\qquad h_{v\bar w} = 2(u-v)\phi_{uw} - 2\phi_w,\qquad h_{\bar w\bar w} = 2(u-v)\phi_{uu} - 4\phi_u. \tag{3.2}$$
Note the exact cancellation of the apparent $(u-v)^{-1}$ singularity in $h_{\bar w\bar w} = \partial_u^2\varphi - \frac{4}{u-v}\partial_u\varphi + \frac{4}{(u-v)^2}\varphi$ upon substituting $\varphi = 2(u-v)\phi$.

For Euclidean boundary momenta $\vec k_p = (k_{pt}, k_{px}, k_{py})$ ($k_{pw} = \frac{1}{2}(k_{px} - i k_{py})$, $k_{p\bar w} = \frac{1}{2}(k_{px} + i k_{py})$, $E_p = \sqrt{k_{pt}^2 + 4 k_{pw} k_{p\bar w}} > 0$, $k_{pu} = \frac{i}{2}(E_p - k_{pt})$, $k_{pv} = -\frac{i}{2}(E_p + k_{pt})$), let $\phi_J(z, \vec x) = \sum_{P} \epsilon_P e^{i \vec k_P \cdot \vec x} \Phi_P(z)$ be the formal multi-particle perturbiner solution of (3.1) with **Dirichlet boundary conditions** $\Phi_p(0) = 1$, $\Phi_P(0) = 0$ ($|P| \ge 2$) and exponential interior decay $\lim_{z\to\infty}\Phi_P(z) = 0$.

**Lemma 3.1 (Exact Dirichlet-to-Neumann Identity and Perturbiner Uniqueness).** *For any generic Euclidean boundary momenta $\vec k_1, \dots, \vec k_N$ with $E_P = |\vec k_P| > 0$, the multi-particle perturbiner $\Phi_P(z)$ is unique, and the $(N+1)$-point single-minus correlator of `arXiv:2610.32957` eq. (4.10) equals the boundary normal derivative:*
$$\mathcal{M}(1^+, \dots, N^+, (N+1)^-) = \int_0^\infty dz\, e^{-z E_{N+1}} (E_{1\dots N}^2 - \partial_z^2)\Phi_{1\dots N}(z) = \left.\partial_z \Phi_{1\dots N}(z)\right|_{z=0} \qquad (\forall\, N \ge 2). \tag{3.3}$$
*Equivalently, $\Pi[J](\vec x) := \partial_z \phi_J(0, \vec x)$ is the generating functional of all single-minus correlators $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$ (with 2-point function $\mathcal{M}_2(1^+, 2^-) = -E_1$).*

*Proof.* By boundary momentum conservation $\vec k_{N+1} = -\vec k_{1\dots N}$, we have $E_{N+1} = E_{1\dots N}$. Integrating eq. (4.10) of `arXiv:2610.32957` by parts twice on $[0, \infty)$ using $\Phi_{1\dots N}(\infty) = 0$, $(E_{N+1}^2 - \partial_z^2)e^{-z E_{N+1}} = 0$, and the Dirichlet condition $\Phi_{1\dots N}(0) = 0$ ($N \ge 2$) gives
$$\int_0^\infty dz\, e^{-z E_{N+1}}(E_{N+1}^2 - \partial_z^2)\Phi_{1\dots N}(z) = \Big[-e^{-z E_{N+1}}(\partial_z + E_{N+1})\Phi_{1\dots N}(z)\Big]_0^\infty = \partial_z \Phi_{1\dots N}(0).$$
Uniqueness follows by induction on $|P|$: the difference of any two decaying solutions at fixed word $P$ obeys $(\partial_z^2 - E_P^2)h = 0$ with $h(0) = h(\infty) = 0$, hence $h \equiv 0$. The same induction proves uniqueness of decaying solutions to the linearized bulk PDE $(\Box_{\mathbb{R}^4} - \mathcal{L}_{\mathrm{NL}}[\phi_J])\psi = 0$ with prescribed Dirichlet boundary data $\psi|_{z=0} = \delta J$: necessarily $\psi = D_J \phi_J[\delta J]$. $\square$

### 3.2 Exact Curved Twistor Lax Pair for Lipstein–Nagy's $\mathrm{AdS}_4$ SDG Equation

**Theorem 3.2 (Exact Curved Twistor Lax Pair).** *On $\mathrm{AdS}_4 \times \mathbb{CP}^1_\zeta$, define the two vector fields*
$$\begin{aligned}
V_1 &:= \partial_{\bar w} + \zeta\partial_u + \frac{1}{8}\big((u-v)\phi_{uw} - \phi_w\big)\partial_u - \frac{1}{8}\big((u-v)\phi_{uu} - 2\phi_u\big)\partial_w + (\partial_u\Psi)\,\partial_\zeta, \\
V_2 &:= \partial_v + \zeta\partial_w + \frac{1}{8}(u-v)\phi_{ww}\,\partial_u - \frac{1}{8}\big((u-v)\phi_{uw} - \phi_w\big)\partial_w + (\partial_w\Psi)\,\partial_\zeta,
\end{aligned} \tag{3.4}$$
*where $\Psi := \frac{1}{8}\big(2\zeta\phi_w + \phi_u + \phi_v\big)$. Then their Lie bracket satisfies the exact off-shell identities*
$$[V_1, V_2]_v = [V_1, V_2]_{\bar w} = 0,\qquad [V_1, V_2]_u = \frac{u-v}{32}\,\partial_w\mathcal{E}[\phi],\qquad [V_1, V_2]_w = -\frac{u-v}{32}\,\partial_u\mathcal{E}[\phi] + \frac{1}{32}\mathcal{E}[\phi], \tag{3.5}$$
*and $[V_1, V_2]_\zeta \equiv 0 \pmod{\mathcal{E}[\phi], \partial\mathcal{E}[\phi]}$. Hence $[V_1, V_2] = 0$ if and only if $\phi$ solves the $\mathrm{AdS}_4$ self-dual gravity equation (3.1).*

*Proof.* Direct expansion of $[V_1, V_2]$ (verified symbolically in `verify_all.py`, Module 3). At $\phi = 0$, $V_1^{(0)} = \partial_{\bar w} + \zeta\partial_u$ and $V_2^{(0)} = \partial_v + \zeta\partial_w$ annihilate the Poincaré twistor coordinates $\mu^{\dot 0} = w\lambda_1 - v\lambda_0$, $\mu^{\dot 1} = u\lambda_1 - \bar w\lambda_0$ ($\zeta = \lambda_0/\lambda_1$). The Poincaré contact 1-form $\tau_\Lambda = (\mu^{\dot 1} d\lambda_0 - \lambda_0 d\mu^{\dot 1}) + (\lambda_1 d\mu^{\dot 0} - \mu^{\dot 0} d\lambda_1)$ restricts on any twistor line $L_x$ to
$$\tau_\Lambda\big|_{L_x} = (u - v)(\lambda_1 d\lambda_0 - \lambda_0 d\lambda_1) = 2 z\,\langle d\lambda\,\lambda\rangle, \tag{3.6}$$
which vanishes precisely at the conformal boundary $z = 0$ (Legendrian twistor lines). Notice that unlike flat-space self-dual gravity ($\Lambda = 0$), the nonzero $\partial_\zeta$ terms $(\partial_u\Psi)\partial_\zeta, (\partial_w\Psi)\partial_\zeta$ couple adjacent spectral orders $\zeta^{n-1}, \zeta^n, \zeta^{n+1}$ in the Ward hierarchy. $\square$

---

## 4. Complete Lie Point Symmetry Algebra $\mathfrak{g}_{\mathrm{pt}}$ and Exact All-Multiplicity Soft Ward Identities

### 4.1 Complete Classification of Lie Point Symmetries of (3.1)

**Theorem 4.1 (Complete Classification of Lie Point Symmetries).** *Every affine-linear Lie point symmetry $\delta\phi = \xi^u \partial_u\phi + \xi^v \partial_v\phi + \xi^w \partial_w\phi + \xi^{\bar w}\partial_{\bar w}\phi + W\phi + F$ of the nonlinear $\mathrm{AdS}_4$ self-dual gravity PDE (3.1) is uniquely parametrized by $(X, Y, Z, f_0)$, where $X(\bar w) = c_0 + c_1 \bar w + c_2 \bar w^2 \in \mathfrak{sl}_2(\mathbb{C})$ and $Y(v, \bar w), Z(v, \bar w), f_0(v, \bar w)$ are arbitrary smooth functions of $(v, \bar w)$, via:*
$$\begin{aligned}
\xi^{\bar w} &= X(\bar w), \qquad \xi^v = Y(v, \bar w), \qquad \xi^u = Y(v, \bar w) + (u - v)\,Y_v(v, \bar w), \\
\xi^w &= \big(2 Y_v(v, \bar w) - X'(\bar w)\big) w + Y_{\bar w}(v, \bar w)\, u + Z(v, \bar w), \qquad W = 2 X'(\bar w) - 3 Y_v(v, \bar w), \\
F &= -4 Y_{\bar w\bar w} u^2 + (4 X'' - 8 Y_{v\bar w}) u w - 4 Y_{vv} w^2 + (-4 Z_{\bar w} + 4 v Y_{\bar w\bar w}) u \\
  &\quad + (-4 v X'' + 4 v Y_{v\bar w} + 4 Y_{\bar w} - 4 Z_v) w + f_0(v, \bar w).
\end{aligned} \tag{4.1}$$
*Moreover, $\mathfrak{g}_{\mathrm{pt}} = \{(X, Y, Z, f_0)\}$ satisfies:*
1. ***Boundary tangency:*** $\xi^u - \xi^v = (u - v) Y_v = 2 z\, Y_v$ vanishes identically at $z = 0$ for every element of $\mathfrak{g}_{\mathrm{pt}}$.
2. ***Exact closure & ideal structure:*** $\mathfrak{g}_{\mathrm{pt}}$ is a closed infinite-dimensional Lie algebra with infinite-dimensional abelian ideal $I_0 = \{(0,0,0,f_0)\}$ (pure Hertz-potential gauge: $\delta h_{\alpha\beta} \equiv 0$) and 2-step nilpotent ideal $I_1 = \{(0,0,Z,f_0)\}$ ($[I_1, I_1] \subseteq I_0$). The quotient $\mathfrak{g}_{\mathrm{pt}}/I_1 \cong \mathfrak{sl}_2(\mathbb{C})_{\bar w} \ltimes (\mathrm{Vect}(\mathbb{C}_v) \otimes \mathbb{C}[\bar w])$.
3. ***Homogeneous subalgebra ($F = 0$):*** Setting $F \equiv 0$ uniquely selects the **7-dimensional maximal parabolic subalgebra** $\mathfrak{p}_7 = \mathrm{span}\{P_t, P_w, P_{\bar w}, D, J_{xy}, R_-, K_w\} \subset \mathfrak{so}(5, \mathbb{C})$.
4. ***Zero Weyl curvature:*** For every $(X, Y, Z, f_0) \in \mathfrak{g}_{\mathrm{pt}}$, the linearized metric perturbation $h_{\alpha\beta}(F)$ in (3.2) has **identically vanishing linearized Weyl tensor**, $C^{(1)}_{abcd}[h(F)] \equiv 0$.

*Proof.* Equating coefficients of all quadratic jet monomials in $\mathcal{E}_{\mathrm{lin}}(\delta\phi) - \xi^a \partial_a \mathcal{E} - C\mathcal{E} = 0$ (where $C = W + \partial_w \xi^w + \partial_{\bar w}\xi^{\bar w}$ from the coefficient of $\phi_{w\bar w}$):
- Vanishing of $\phi_{uu}\phi_{vw}, \phi_{ww}\phi_{uv}, \phi_{uu}\phi_{w\bar w}, \phi_{ww}\phi_{u\bar w}$ forces $\partial_u\xi^v = \partial_w\xi^v = \partial_u\xi^{\bar w} = \partial_w\xi^{\bar w} = 0$, so $\xi^v = Y(v, \bar w)$ and $\xi^{\bar w} = X(v, \bar w)$.
- Vanishing of $\phi_w^2, \phi_{uw}\phi_w, \phi_{uu}\phi_{ww}, \phi_{ww}\phi_u, \phi_{uu}\phi_w, \phi_u\phi_{uw}, \phi_{ww}\phi_w$ yields $W + \partial_u\xi^u + \partial_w\xi^w - \partial_{\bar w}\xi^{\bar w} = 0$, $\partial_u((\xi^u - \xi^v)/(u-v)) = 0$, $\partial_w\xi^u = 0$, $\partial_u W = \partial_w W = 0$, $\partial_u^2\xi^w = \partial_u\partial_w\xi^w = \partial_w^2\xi^w = 0$.
- The linear $\Box_{\mathbb{R}^4}$ coefficients of $\phi_{u\bar w}, \phi_{vw}, \phi_{uv}$ and the $(u-v)^0$ part of $\phi_{uu}$ (since $\mathcal{L}_{\mathrm{NL}}(F, \phi)$ contributes only $\phi_{uu}, \phi_{uw}, \phi_{ww}$, with $\phi_{uu}$ proportional to $(u-v)\partial_w^2 F$) force $\partial_v X = 0$ (so $X = X(\bar w)$), $\xi^u = Y + (u-v)Y_v$, $\xi^w = (2Y_v - X')w + Y_{\bar w} u + Z(v, \bar w)$, and $W = 2X' - 3Y_v$.
- Matching the remaining $\phi_{uu}, \phi_u, \phi_w, \phi_{uw}, \phi_{ww}$ coefficients uniquely determines all $(u, w)$-dependent terms of $F$ as in (4.1), at most quadratic in $(u, w)$. Finally, $\Box_{\mathbb{R}^4} F = 0$ reduces to $4(u - v) X'''(\bar w) = 0$, forcing $X'''(\bar w) = 0$, i.e., $X \in \mathfrak{sl}_2(\mathbb{C})$.
- Setting $F \equiv 0$ forces $Y_{\bar w\bar w} = Y_{vv} = 0$, $Y_{v\bar w} = \frac{1}{2}X'' = c_2$, $Z_{\bar w} = 0$, $Z_v = Y_{\bar w} = c$, and $f_0 = 0$, leaving exactly $7$ parameters $(c_0, c_1, c_2; a, b, c; d)$ corresponding to $(P_{\bar w}, J_{xy}, K_w; P_t, D, R_-; P_w) = \mathfrak{p}_7$.
- Closure, ideal structure, and $C^{(1)}_{abcd}[h(F)] \equiv 0$ follow by direct computation (verified symbolically in `verify_all.py`, Module 4). $\square$

---

### 4.2 Master Dirichlet-to-Neumann Ward Identity

Let $S = (X, Y, Z, f_0) \in \mathfrak{g}_{\mathrm{pt}}$ be any polynomial symmetry, so $\delta_S \phi = L_S[\phi] + F_S$ where $L_S[\phi] = \xi^a \partial_a \phi + W\phi$. Because $\xi^u - \xi^v = 2 z Y_v$, writing $\xi^u\partial_u + \xi^v\partial_v = (Y + z Y_v)(-i\partial_t) + z Y_v \partial_z$ shows that at $z = 0$ ($u = v = i t$):
$$L_S[\phi_J]\Big|_{z=0} = L_{S,\partial}[J] := \Big(Y|_{z=0}(-i\partial_t) + \xi^w|_{z=0}\partial_w + X(\bar w)\partial_{\bar w} + W|_{z=0}\Big) J(\vec x), \tag{4.2}$$
with **zero** $\partial_z\phi_J|_{z=0}$ dependence, and
$$\partial_z\big(L_S[\phi_J]\big)\Big|_{z=0} = \big(L_{S,\partial} + Y_v|_{z=0}\big)\Pi[J](\vec x) + L_{S,\mathrm{ct}}[J](\vec x), \tag{4.3}$$
where $L_{S,\mathrm{ct}}[J]$ is purely linear in $J$ (hence vanishes on all $N \ge 2$ functional derivatives).

**Theorem 4.2 (Master All-Multiplicity Ward Identity).**
1. *For every homogeneous symmetry $S \in \mathfrak{p}_7$ ($F_S = 0$), polynomiality implies $L_S[\phi_J](z) \to 0$ exponentially as $z \to \infty$, so uniqueness (Lemma 3.1) yields $L_S[\phi_J] = D_J\phi_J[L_{S,\partial} J]$. Differentiating in $z$ at $z = 0$ and evaluating at $\vec x = 0$ yields the exact homogeneous Ward identities for all $N \ge 2$ (and $N = 1$ up to $L_{S,\mathrm{ct}}$):*
   - *Boundary translations $P_t, P_w, P_{\bar w}$:* $\sum_{a=1}^{N+1} \vec k_a = 0$.
   - *Dilatation $D$ ($X = \bar w, Y = v$):* $\sum_{a=1}^{N} \vec k_a \cdot \partial_{\vec k_a}\,\mathcal{M}_{N+1} = N\,\mathcal{M}_{N+1}$.
   - *Abelian rotation $J_{xy} = L_0$ ($X = -\bar w, Y = 0$):* $\sum_{a=1}^{N} (k_{aw}\partial_{k_{aw}} - k_{a\bar w}\partial_{k_{a\bar w}})\,\mathcal{M}_{N+1} = 2(N - 1)\,\mathcal{M}_{N+1}$.
   - *Lowering rotation $R_- = L_-$ ($Y = \bar w, Z = v$):* $\sum_{a=1}^{N} (2 k_{aw}\partial_{k_{at}} - k_{at}\partial_{k_{a\bar w}})\,\mathcal{M}_{N+1} = 0$.
   - *Special conformal generator $K_w$ ($X = \bar w^2, Y = v\bar w$):*
     $$\hat{\mathcal{K}}_w\,\mathcal{M}(1^+, \dots, N^+, (N+1)^-) := \sum_{a=1}^{N}\left(k_{at}\frac{\partial^2}{\partial k_{at}\partial k_{a\bar w}} + k_{a\bar w}\frac{\partial^2}{\partial k_{a\bar w}^2} - k_{aw}\frac{\partial^2}{\partial k_{at}^2} + \frac{\partial}{\partial k_{a\bar w}}\right)\mathcal{M}(1^+, \dots, N^+, (N+1)^-) = 0. \tag{4.4}$$

2. *For any inhomogeneous symmetry $S = (0, Y, Z, f_0) \in \mathfrak{g}_{\mathrm{pt}}$ whose shift $F_S$ equals a soft Taylor coefficient $\mathcal{T}[\phi_s]$ of the single-particle positive-helicity wave $\phi_s(x, z) = e^{i\vec k_s\cdot\vec x - E_s z}$ (with $L_{S,\partial}$ vanishing at $\vec x = 0$), let $\delta^{\mathrm{soft}}\phi = F_S + \psi^{\mathrm{soft}}$ be the corresponding Taylor coefficient of $\left.\frac{\partial}{\partial\alpha}\phi_{J + \alpha\phi_s}\right|_{\alpha=0}$ (so $\psi^{\mathrm{soft}}|_{z=0} = 0$ and $\psi^{\mathrm{soft}}(\infty) = 0$). Then $\Delta\psi := \psi^{\mathrm{soft}} - L_S[\phi_J]$ solves the homogeneous linearized PDE, decays exponentially as $z \to \infty$, and satisfies $\Delta\psi|_{z=0} = -L_{S,\partial}[J]$. By Lemma 3.1, $\psi^{\mathrm{soft}} = L_S[\phi_J] + D_J\phi_J[-L_{S,\partial} J]$. Differentiating in $z$ at $z = 0$ and evaluating at $\vec x = 0$ gives, for **all $N \ge 2$**,*
   $$\mathcal{T}\big[\mathcal{M}(1^+, \dots, N^+, s^+, (N+2)^-)\big] = \sum_{a=1}^{N} \big(-\widehat{L}_{S,\partial}^{(a)}\big)\,\mathcal{M}(1^+, \dots, N^+, (N+1)^-), \tag{4.5}$$
   *where $\widehat{L}_{S,\partial}^{(a)}$ is obtained from $L_{S,\partial}$ by mapping $-i\partial_t \mapsto k_{at}$, $\partial_w \mapsto i k_{aw}$, $\partial_{\bar w} \mapsto i k_{a\bar w}$ to the left of $t \mapsto -i\partial_{k_{at}}$, $w \mapsto -i\partial_{k_{aw}}$, $\bar w \mapsto -i\partial_{k_{a\bar w}}$.*

*Proof.* Multilinearity of $\Pi[J]$ in the boundary modes $J(\vec x) = \sum_{a=1}^N \epsilon_a e^{i \vec k_a \cdot \vec x}$ implies that for any operator $P(\vec x) D(\partial_{\vec x})$,
$$P(\vec x) D(\partial_{\vec x}) e^{i \vec k_a \cdot \vec x} = D(i \vec k_a)\,P(-i\partial_{\vec k_a}) e^{i \vec k_a \cdot \vec x},$$
so inserting $-L_{S,\partial}[J]$ into the $a$-th slot of $\Pi[J](\vec x) = e^{i \vec k_{1\dots N}\cdot \vec x} \mathcal{M}(1^+, \dots, N^+, (N+1)^-)$ and evaluating at $\vec x = 0$ pulls out $-\widehat{L}_{S,\partial}^{(a)}$ acting directly on $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$, while $(L_{S,\partial} + Y_v|_{z=0})\Pi[J]|_{\vec x = 0} = (2 X'(0) - 2 Y_v(0,0))\mathcal{M}$ vanishes whenever $X'(0) = Y_v(0,0) = 0$. $\square$

---

### 4.3 Explicit All-Order ($r = 0, 1, 2$) Soft Ward Identities and Resummed Finite-Shift Identities

Parametrize the soft positive-helicity momentum $\vec k_s$ by $(\omega_s, z_s, \bar z_s)$:
$$k_{st} = \frac{\omega_s}{2}(z_s\bar z_s - 1),\qquad k_{sw} = \frac{\omega_s}{2} z_s,\qquad k_{s\bar w} = \frac{\omega_s}{2}\bar z_s,\qquad E_s = \frac{\omega_s}{2}(1 + z_s\bar z_s), \tag{4.6}$$
so $k_{su} = \frac{i}{2}\omega_s$, $k_{sv} = -\frac{i}{2}\omega_s z_s\bar z_s$, and the soft bulk-to-boundary wave decomposes cleanly by $\bar z_s$-degree:
$$\phi_s(x, z) = \exp\!\left[\frac{\omega_s}{2}\big(A + \bar z_s B\big)\right] = \sum_{d=0}^{\infty}\sum_{r=0}^{d}\frac{\omega_s^d\,\bar z_s^{d-r}}{2^d\,r!\,(d-r)!}\,A^r B^{d-r}, \qquad A := -u + i z_s w,\quad B := z_s v + i\bar w. \tag{4.7}$$
Here $A$ has degree $1$ in $(u, w)$ and $B$ depends solely on $(v, \bar w)$. Therefore **every** term with $r \in \{0, 1, 2\}$ at **every** soft order $d \ge r$ lies identically in the shift space $F(\mathfrak{g}_{\mathrm{pt}})$! Explicitly, defining the directional boundary-momentum derivative
$$\mathcal{D}_a := z_s\frac{\partial}{\partial k_{at}} + \frac{\partial}{\partial k_{a\bar w}}, \tag{4.8}$$
Theorem 4.2 produces three exact all-multiplicity ($N \ge 2$), all-order ($d \ge r$) theorems:

1. **Exact $r = 0$ Vanishing Tower (all $d \ge 0$, $N \ge 2$; from $f_0 = \frac{1}{2^d d!} B^d$, $L_S = 0$):**
   $$\big[\omega_s^d \bar z_s^d\big]\,\mathcal{M}(1^+, \dots, N^+, s^+, (N+2)^-) = 0 \qquad (\forall\, d \ge 0,\; \forall\, N \ge 2). \tag{4.9}$$
   In particular, $\lim_{\varepsilon\to 0}\mathcal{M}(1^+, \dots, N^+, (\varepsilon s)^+, (N+2)^-) = 0$, and at every soft order $\omega_s^d$ the correlator is a polynomial in $\bar z_s$ of degree at most $d - 1$.

2. **Exact $r = 1$ Supertranslation Tower (all $d \ge 1$, $N \ge 2$; from $Z_{d,1} = -\frac{i}{4\cdot 2^d d!} B^d$):**
   $$\big[\omega_s^d \bar z_s^{d-1}\big]\,\mathcal{M}(1^+, \dots, N^+, s^+, (N+2)^-) = -\frac{1}{4\cdot 2^d d!}\sum_{a=1}^{N} k_{aw}\,\mathcal{D}_a^d\,\mathcal{M}(1^+, \dots, N^+, (N+1)^-). \tag{4.10}$$
   - At $d = 1$, this is the **exact all-multiplicity leading soft graviton Ward identity** (valid for all $N \ge 2$, and for $N = 1$ with the contact term $-\frac{1}{4}k_{sw} k_{1w}$ acting on $\mathcal{M}_2 = -E_1$):
     $$\lim_{\varepsilon\to 0}\frac{1}{\varepsilon}\mathcal{M}(1^+, \dots, N^+, (\varepsilon s)^+, (N+2)^-) = \frac{i}{4}\sum_{a=1}^{N} k_{aw}\!\left(k_{su}\frac{\partial}{\partial k_{a\bar w}} + i k_{sw}\frac{\partial}{\partial k_{at}}\right)\!\mathcal{M}(1^+, \dots, N^+, (N+1)^-). \tag{4.11}$$
     *Remark on `arXiv:2411.04172`:* At $N = 2$ ($\mathcal{M}_4 \to \mathcal{M}_3$), every cubic tree attaches $s^+$ to an external leg, so (4.11) coincides with Chowdhury et al.'s $\sum_{a\in\{1,2,4\}}\frac{k_{aw}X_{a|s}}{2 E_a}\partial_{E_a}\mathcal{M}_3$. Starting at $N = 3$ ($\mathcal{M}_5 \to \mathcal{M}_4$), internal-line attachments enter at $\mathcal{O}(\varepsilon^1)$ and the naive external-leg $\partial_{E_a}$ formula **fails** (relative error $\approx 0.325$, confirmed in `verify_all.py`, Module 8), whereas (4.11) automatically differentiates both external and internal energies/momenta and holds exactly for all $N \ge 2$.

3. **Exact $r = 2$ Superrotation Tower (all $d \ge 2$, $N \ge 2$; from $Y_{d,2} = \frac{1}{2^{d+3}d!} B^d$, $Z_{d,2} = \frac{i d}{2^{d+3}d!} v B^{d-1}$):**
   $$\big[\omega_s^d \bar z_s^{d-2}\big]\,\mathcal{M}(1^+, \dots, N^+, s^+, (N+2)^-) = \frac{1}{2^{d+3} d!}\sum_{a=1}^{N}\left[-k_{at}\,\mathcal{D}_a^d + 2d\,k_{aw}\!\left(\frac{\partial}{\partial k_{at}} - z_s\frac{\partial}{\partial k_{aw}}\right)\!\mathcal{D}_a^{d-1} + 3 d z_s\,\mathcal{D}_a^{d-1}\right]\mathcal{M}(1^+, \dots, N^+, (N+1)^-). \tag{4.12}$$
   - Combining $d = 2, r = 2$ (from (4.12)) with $d = 2, r = 1$ (from (4.10)) gives the **exact all-multiplicity subleading $\mathcal{O}(\varepsilon^2)$ soft graviton Ward identity** (explicitly verified to $15$–$20$ significant digits on $\mathcal{M}_4 \to \mathcal{M}_3$, $\mathcal{M}_5 \to \mathcal{M}_4$, and $\mathcal{M}_6 \to \mathcal{M}_5$ in `verify_all.py`, Module 8!).

4. **Resummed Finite-Shift Ward Identities (Summing ALL $d$ Simultaneously):** Taking the double-scaling limit $\omega_s \to 0$ with $\eta := \omega_s \bar z_s$ held fixed (so $\vec k_s \to \vec\Delta_s := (\frac{\eta}{2} z_s, 0, \frac{\eta}{2})$ in $(k_t, k_w, k_{\bar w})$ coordinates) and denoting the finite momentum-shift operator on leg $a$ by $(T_{\vec\Delta_s}^{(a)} f)(\dots, \vec k_a, \dots) := f(\dots, \vec k_a + \vec\Delta_s, \dots) = \sum_{d=0}^\infty \frac{(\eta/2)^d}{d!}\mathcal{D}_a^d f$, summing (4.9), (4.10), and (4.12) over all $d$ gives the closed-form non-perturbative-in-$\eta$ identities for all $N \ge 2$:
   $$\lim_{\substack{\omega_s\to 0 \\ \eta = \omega_s\bar z_s\text{ fixed}}} \mathcal{M}_{N+1} = 0, \qquad \lim_{\substack{\omega_s\to 0 \\ \eta = \omega_s\bar z_s\text{ fixed}}} \frac{1}{\omega_s}\mathcal{M}_{N+1} = -\frac{1}{4\eta}\sum_{a=1}^{N} k_{aw}\big(T_{\vec\Delta_s}^{(a)} - 1\big)\mathcal{M}_N, \tag{4.13}$$
   $$\lim_{\substack{\omega_s\to 0 \\ \eta = \omega_s\bar z_s\text{ fixed}}} \frac{1}{\omega_s^2}\Big(\mathcal{M}_{N+1} - \omega_s[\omega_s^1]\mathcal{M}_{N+1}\Big) = \sum_{a=1}^{N}\left[-\frac{k_{at}}{8\eta^2}\!\left(T_{\vec\Delta_s}^{(a)} - 1 - \frac{\eta}{2}\mathcal{D}_a\right) + \frac{k_{aw}}{8\eta}\!\left(\frac{\partial}{\partial k_{at}} - z_s\frac{\partial}{\partial k_{aw}}\right)\!(T_{\vec\Delta_s}^{(a)} - 1) + \frac{3 z_s}{16\eta}\big(T_{\vec\Delta_s}^{(a)} - 1\big)\right]\!\mathcal{M}_N. \tag{4.14}$$

All identities (4.4), (4.9)–(4.14) have been verified directly on the differential amplitude operator representation (`arXiv:2610.32957` eqs. (4.12), (4.15)–(4.19)) through $5$ points (all $12$ caterpillar and $3$ snowflake diagrams) and via the exact perturbiner through $6$ points (`verify_all.py`, Modules 5, 6, 8).

---

## 5. Three Exact Obstructions to Realizing $\mathcal{L}_\Lambda w_{1+\infty}$, $\mathfrak{g}_P$, or $\mathfrak{g}_{\mathrm{LN}}$ on the Scalar Dirichlet Correlators

We now prove rigorously why **none** of the three deformed $w_{1+\infty}$ algebras ($\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$, $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$, or $\mathfrak{g}_{\mathrm{LN}}$) is realized on the scalar Dirichlet correlators $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$ of `arXiv:2610.32957`.

### 5.1 Obstruction 1: Exact Failure of $\mathrm{SO}(3) \subset \mathfrak{so}(5, \mathbb{C})$ Even at 3 Points (No-Go Against Arbitrary Single-Leg Dressings)

Both $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$ and $\mathfrak{g}_P$ contain the full 10-dimensional $\mathrm{AdS}_4$ isometry algebra $\mathfrak{so}(5, \mathbb{C})$, which in Poincaré coordinates contains the 3D boundary rotation algebra $\mathfrak{so}(3) = \mathrm{span}\{L_0, L_-, L_+\}$, where $L_+ = 2 k_{\bar w}\partial_{k_t} - k_t\partial_{k_w}$ preserves every Euclidean energy $E_a = \sqrt{k_{at}^2 + 4 k_{aw} k_{a\bar w}}$.

**Theorem 5.1 (Exact $\mathrm{SO}(3)$ No-Go Theorem on $\mathcal{M}_3$).** *There do **not** exist smooth nonzero single-leg dressing functions $g_1(\vec k_1), g_2(\vec k_2), g_3(\vec k_3)$ (including any spinor-helicity polarization factor or Neumann rescaling) such that the dressed 3-point correlator $\widetilde{\mathcal{M}}_3(\vec k_1, \vec k_2) := g_1(\vec k_1) g_2(\vec k_2) g_3(-\vec k_1 - \vec k_2)\,\mathcal{M}_3(1^+, 2^+, 3^-)$ is annihilated by $L_+ = L_+^{(1)} + L_+^{(2)}$.*

*Proof.* If $L_+ \widetilde{\mathcal{M}}_3 = 0$, then $H(\vec k_1, \vec k_2) := L_+(\mathcal{M}_3)/\mathcal{M}_3$ must decompose as $H(\vec k_1, \vec k_2) = f_1(\vec k_1) + f_2(\vec k_2) + f_3(\vec k_1 + \vec k_2)$ with $f_a = -L_+ \ln g_a$. Restricting to the analytic 2-parameter family $\vec k_1 = (-a, 0, 1)$, $\vec k_2 = (b, 1, 0)$ ($a, b > 0$, where $E_1 = a > 0$, $E_2 = b > 0$, $\vec k_1 + \vec k_2 = (b - a, 1, 1)$, $E_3 = \sqrt{(b - a)^2 + 4} \ge 2 > 0$, lying in the same connected analytic domain as real Euclidean momenta with no branch cuts crossed), any such decomposition restricts to $H_{\mathrm{sl}}(a, b) = \tilde f_1(a) + \tilde f_2(b) + \tilde f_3(b - a)$, whose mixed partial derivative $\partial_a \partial_b H_{\mathrm{sl}}(a, b) = -\tilde f_3''(b - a)$ must depend **only on $b - a$** — in particular, it must be **constant** along the diagonal $b = a$ (where $\vec k_1 + \vec k_2 = (0, 1, 1)$ is real Euclidean and constant with $E_3 = 2$).

Direct computation on $\mathcal{M}_3 = X_{1|2}\big(\frac{k_{2w}-k_{1w}}{E_{1,2,3}} + \frac{X_{1|2}}{E_{1,2,3}^2}\big)$ gives (using $L_+(E_a) = 0$):
$$\mathcal{M}_3\big|_{\mathrm{sl}} = \frac{a(E_3 + 2a + b)}{(E_3 + a + b)^2},\qquad H_{\mathrm{sl}}(a, b) = -\frac{E_3(a^2 + 2ab + 1) + a^3 + 5a^2 b + 2a b^2 + 3a + b}{a(E_3 + 2a + b)},$$
and evaluating $\partial_a \partial_b H_{\mathrm{sl}}$ along $b = a$ ($E_3 = 2$, using $\partial_a E_3 = -\frac{b-a}{E_3}$, $\partial_b E_3 = +\frac{b-a}{E_3}$) yields
$$\left.\frac{\partial^2 H_{\mathrm{sl}}}{\partial a\,\partial b}\right|_{b=a,\, E_3=2} = \frac{3 a^3 - 2 a^2 - 11 a - 10}{2(3 a + 2)^3}, \tag{5.1}$$
which equals $-\frac{2}{25}$ at $a = 1$ and $-\frac{1}{64}$ at $a = 2$, hence is strictly non-constant. Independently, on purely real Euclidean momenta $\vec k_1 = (1.3, 0.7, -1.1)$, $\vec k_2 = (-0.9, 1.5, 0.4)$, the shift $\vec k_1 \to \vec k_1 + (s,0,0), \vec k_2 \to \vec k_2 - (s,0,0)$ holding $\vec k_1 + \vec k_2$ fixed gives $|\Delta(\partial_{k_{1t}}\partial_{k_{2t}} H)| \approx 5.04 \times 10^{-3} \neq 0$ (`verify_all.py`, Module 7). $\square$

*Geometric origin of Obstruction 1:* In twistor space, the light-cone gauge $h_{u\mu} = h_{w\mu} = 0$ fixes the hyperplane $\{\lambda_0 = 0\} \subset \mathbb{PT}$. Under the Poincaré bracket $\{h, \lambda_0\}_P = -\partial_{\mu^{\dot 1}} h$, only the $7$ quadratic Hamiltonians with $\partial_{\mu^{\dot 1}} h|_{\lambda_0=0} = 0$ (precisely $\mathfrak{p}_7$) preserve the light-cone gauge linearly; the $3$ missing isometries ($R_+, K_{\bar w}, K_t$, dual to $(\mu^{\dot 1})^2, \mu^{\dot 1}\mu^{\dot 0}, \mu^{\dot 1}\lambda_1$) require field-dependent compensating diffeomorphisms. Simultaneously, imposing the scalar Dirichlet condition $\Phi_p(z) = e^{-E_p z}$ generates the light-cone metric propagator $h_{\bar w\bar w} = 4 k_u(-i - k_u z) e^{-E z}$ depending on $k_u = \frac{i}{2}(E - k_t)$ rather than the $\mathrm{SO}(3)$-invariant graviton propagator $(1 + E z)e^{-E z}$.

### 5.2 Obstruction 2: Termination of Local Linear Symmetries at $r = 2$ and Boundary Mixing at $r \ge 3$

By Theorem 4.1, $\mathfrak{g}_{\mathrm{pt}}$ is the **complete** Lie point symmetry algebra of (3.1):
- Every element of $\mathfrak{g}_{\mathrm{pt}}$ has shift $F$ of degree $r \le 2$ in $(u, w)$ and **vanishing linearized Weyl curvature** $C^{(1)}_{abcd}[h(F)] \equiv 0$, so $\mathfrak{g}_{\mathrm{pt}}$ captures exclusively residual light-cone diffeomorphisms (the $\Lambda$-BMS-like supertranslation/superrotation truncation $r \le 2$), never genuine higher-spin $w_{1+\infty}$ generators carrying bulk Weyl curvature (which appear at $r \ge 4$, e.g. $C^{(1)}_{u\bar w u\bar w}[h(u^4)] = -24(u-v) \neq 0$).
- Algebraically, $\mathfrak{g}_{\mathrm{pt}}$ has the infinite-dimensional 2-step nilpotent ideal $I_1 = \{Z, f_0\}$ and contains no $\mathfrak{so}(5, \mathbb{C})$ subalgebra, so $\mathfrak{g}_{\mathrm{pt}}$ is not isomorphic to $\mathfrak{g}_{\mathrm{TZ}}$, $\mathfrak{g}_P$, or $\mathfrak{g}_{\mathrm{LN}}$.
- For $r \ge 3$ (starting with $F = u^3$, which gives $\mathcal{E}_{\mathrm{lin}}(u^3) = 3 u v\,\phi_{ww}$, and symmetrically for $R_+$ whose linear defect involves $\phi_{vw}, \phi_{u\bar w}, \phi_{uv}$), Theorem 4.1 proves no local first-order symmetry exists. Constructing the bulk symmetry via the curved Lax pair (3.4) requires solving $\Box_{\mathbb{R}^4} \psi = 3 u v\,\phi_{ww} + \mathcal{O}(\phi^2)$ and iterating the coupled $\partial_\zeta$ hierarchy, which introduces both (a) **nonlinear $\mathcal{O}(\phi^2)$** terms (violating linear single-leg Ward identities linking $\mathcal{M}_{N+1}$ to $\mathcal{M}_N$) and (b) **non-tangential $\partial_v, \partial_u$** terms (e.g. $\Box_{\mathbb{R}^4}(\frac{3}{4} u v \bar w \phi_w) = 3 u v \phi_{ww} - 3 v\bar w \phi_{vw} - 3 u\bar w\phi_{uw} - 3\bar w\phi_w$), whose boundary restriction at $z = 0$ contains $\partial_z\phi|_{z=0} = \Pi[J]$, mixing the Dirichlet source $J$ with the Neumann response $\Pi[J]$.

### 5.3 Obstruction 3: Incompatibility of Physical Metric Dirichlet Conditions with Pure Self-Duality

In full $\mathrm{AdS}_4$ gravity, standard metric Dirichlet boundary conditions fix the conformal boundary metric $\delta g_{(0)ij} = 0$, which forces the linearized boundary Cotton tensor — and hence the linearized magnetic Weyl boundary datum — to vanish: $\mathcal{B}_{ij} = 0$ (`arXiv:2609.36764` eq. (4.3)). On a purely self-dual configuration ($C^{(-)} = 0$), Hodge duality gives $\mathcal{B}^{(+)}_{ij} = i\mathcal{E}^{(+)}_{ij}$ (Lorentzian; $\mathcal{B}^{(+)}_{ij} = \mathcal{E}^{(+)}_{ij}$ in Euclidean signature). Imposing $\mathcal{B}_{ij} = 0$ together with $C^{(-)} = 0$ therefore forces
$$\mathcal{E}^{(+)}_{ij} = 0 \quad\text{and}\quad \mathcal{B}^{(+)}_{ij} = 0 \quad\Longrightarrow\quad C^{(+)}\big|_{z=0} = 0 \quad\Longrightarrow\quad C^{(+)} \equiv 0$$
throughout the bulk (exact gravitational counterpart of $F^- = 0 \land n^\mu\star F_{\mu\nu}|_{z=0} = 0 \implies F \equiv 0$ in `arXiv:2608.27731`).

By contrast, evaluating (3.2) on the multi-particle perturbiner $\Phi_P(z)$ ($|P| \ge 2$) of `arXiv:2610.32957` at $z = 0$ ($u = v$, $\Phi_P(0) = 0 \implies \partial_t \Phi_P(0) = \partial_w \Phi_P(0) = 0$ and $\partial_u \Phi_P(0) = \frac{1}{2}\partial_z \Phi_P(0)$) gives:
$$h_{vv}\big|_{z=0} = 0,\qquad h_{v\bar w}\big|_{z=0} = 0,\qquad h_{\bar w\bar w}\big|_{z=0} = -4\,\partial_u\Phi_P(0) = -2\,\partial_z\Phi_P(0) = -2\,\mathcal{M}(1^+, \dots, N^+, (N+1)^-) \neq 0. \tag{5.2}$$
Thus the scalar Dirichlet condition $\Phi_P(0) = 0$ of `arXiv:2610.32957` is **not** a metric Dirichlet boundary condition: it imposes a non-covariant, gauge-dependent chiral condition on $h_{\alpha\beta}$ that leaves $\delta g_{(0)\bar w\bar w} \neq 0$.

---

## 6. Boundary Conditions and Helicity-Paired Realizations Restoring $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$

Combining Theorems 1–3, the unique deformed $w_{1+\infty}$ algebra adapted to the Poincaré patch and $\mathrm{CFT}_3$ light-ray operators is **$\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$** (NOT Taylor–Zhu's ball algebra $\mathfrak{g}_{\mathrm{TZ}}$, and NOT Lipstein–Nagy's $\mathfrak{g}_{\mathrm{LN}}$). Restoring full $\mathfrak{g}_P$ symmetry (including the full $\mathfrak{so}(5,\mathbb{C})$ and all higher-spin $r \ge 3$ curvature-carrying modes) requires resolving **both** the gauge-breaking of light-cone scalar Dirichlet conditions and the self-duality/Dirichlet conflict, which succeeds in precisely two ways:

1. **Chiral (Self-Dual) Boundary Conditions in Purely Self-Dual $\mathrm{AdS}_4$ Gravity:**
   - Replace metric Dirichlet ($\mathcal{B}_{ij} = 0$) and light-cone scalar Dirichlet ($\Phi_P(0) = 0$) by the covariant **chiral self-dual boundary condition**
     $$C^{(-)}\big|_{z=0} = 0 \quad\Longleftrightarrow\quad \mathcal{B}_{ij} - i\,\mathcal{E}_{ij} = 0 \quad (\text{Lorentzian; } \mathcal{B}_{ij} - \mathcal{E}_{ij} = 0\text{ Euclidean}), \tag{6.1}$$
     fixing the anti-self-dual Weyl datum to zero while allowing the self-dual boundary metric / Cotton tensor $\mathcal{B}^{(+)}_{ij} = \pm i \mathcal{E}^{(+)}_{ij}$ to fluctuate (the gravitational analogue of the critical-$\theta$ chiral Neumann boundary condition $n^\mu F^-_{\mu\nu}|_{z=0} = 0$ in `arXiv:2608.27731`).
   - In the twistor Poisson-BF formulation of self-dual $\mathrm{AdS}_4$ gravity (`arXiv:2403.18011` Sec. 4) with Poincaré contact form $\tau_\Lambda$ (3.6), the conformal boundary $z = 0$ is the locus of Legendrian twistor lines $\tau_\Lambda|_{L_x} = 0$. Imposing the chiral boundary condition $G = 0$ near $\lambda_0 = 0, \lambda_1 = 0$ eliminates helicity reflection and realizes the entire Poincaré-patch algebra $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ via the holomorphic boundary Noether charges $\mathcal{H}_\chi = \int_{\partial\Sigma} \chi\, G \wedge \Omega$ ($\chi \in \mathfrak{g}_P$).

2. **Standard Metric Dirichlet Boundary Conditions ($\delta g_{(0)ij} = 0$) with Helicity-Paired Modes in Parity-Invariant $\mathrm{AdS}_4$ Gravity:**
   - If standard metric Dirichlet boundary conditions $\delta g_{(0)ij} = 0$ (hence $\mathcal{B}_{ij} = 0$) are insisted upon, Obstruction 3 forbids a purely self-dual radiative sector. One must work in full (non-self-dual) $\mathrm{AdS}_4$ gravity retaining both helicities, where $\mathcal{B}^{(+)}_{ij} + \mathcal{B}^{(-)}_{ij} = i(\mathcal{E}^{(+)}_{ij} - \mathcal{E}^{(-)}_{ij}) = 0$ pairs positive-helicity modes $w^p_{\bar m, m}$ (Lorentz weights $(\bar h, h)_+ = (p, 3-p)$) with opposite-helicity modes $\bar w^q_{\bar m, m}$ ($(\bar h, h)_- = (3-q, q)$).
   - Matching the Casimir difference $\mathcal{C}_{\bar L} - \mathcal{C}_L$ uniquely fixes $q = 3 - p$, and covariance under the $\mathrm{AdS}_4$ transvections $H_{\bar r, r}$ uniquely fixes the relative normalization $\rho_p = \Lambda^{3-2p}$ (`arXiv:2609.36764`, eq. (4.16); verified in `verify_all.py`, Module 9):
     $$W^p_{\bar m, m} = w^p_{\bar m, m} + \Lambda^{3-2p}\,\bar w^{3-p}_{\bar m, m}, \qquad p \in \tfrac{1}{2}\mathbb{Z},\quad \bar m + p \ge 1,\quad m - p \ge -2. \tag{6.2}$$
   - By Proposition 2.3, the wedge algebra $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ realized on the helicity-paired Dirichlet modes $W^p_{\bar m, m}$ (and equivalently by the $\mathrm{CFT}_3$ ANEC light-ray operators and their conformal descendants in `arXiv:2603.26459`) is **precisely isomorphic to Bittleston et al.'s Poincaré-patch algebra $\mathfrak{g}_P$**.

---

## 7. Verified Primary Sources

- H. Gomez, R. Lipinski Jusinskas, A. Lipstein, C. Lopez-Arcos, *All-multiplicity $\mathrm{AdS}_4$ correlators in the self-dual sector*, `arXiv:2610.32957` (2026).
- H. Krishna, *Dirichlet gravitons in $\mathrm{AdS}_4$ and $\mathcal{L}_\Lambda w_{1+\infty}$ wedge algebra*, `arXiv:2609.36764` (2026).
- A. Lipstein, S. Nagy, *Self-dual gravity and color/kinematics duality in $\mathrm{AdS}_4$*, `arXiv:2304.07141` (2023).
- T. R. Taylor, B. Zhu, *$w_{1+\infty}$ Algebra with a Cosmological Constant and the Celestial Sphere*, `arXiv:2312.00876` (2023).
- R. Bittleston, G. Bogna, S. Heuveline, A. Kmec, L. Mason, D. Skinner, *On $\mathrm{AdS}_4$ deformations of celestial symmetries*, `arXiv:2403.18011` (2024).
- A. Strominger, H. Wei, *Every $\mathrm{CFT}_3$ has an $\mathcal{L}_\Lambda w_{1+\infty}$ Symmetry*, `arXiv:2603.26459` (2026).
- C. Chowdhury, G. Doran, A. Lipstein, R. Monteiro, S. Nagy, K. Singh, *Light-cone actions and correlators of self-dual theories in $\mathrm{AdS}_4$*, `arXiv:2411.04172` (2024).
- S. Heuveline, R. Ruzziconi, A. Sheta, A. Strominger, *Self-Dual Yang-Mills in $\mathrm{AdS}_4$*, `arXiv:2608.27731` (2026).

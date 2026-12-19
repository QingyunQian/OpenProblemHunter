# Gauging polynomial shifts and local frames with a finite polynomial multiplet (Higgs/Stueckelberg phase, generic matter coupling, and flat-limit reductions)

> **Scope (partial result).** This construction provides a gauge- and diffeomorphism-invariant **Higgs/Stueckelberg-phase** formulation for arbitrary finite-dimensional polynomial multipole algebras coupled to curved, torsionful Aristotelian frames via an affine origin, together with $\Theta$-independent couplings for generic charged matter fields and explicit flat-limit reductions to symmetric-tensor dipole and quadrupole gauge theories. It does **not** resolve the curvature obstruction to an unbroken, massless, compensator-free symmetric-tensor gauge theory on general curved manifolds.

---

## 1. Local representation, affine origin, and covariant Stueckelberg fields

Let $V \subset \mathbb{R}[y^1,\ldots,y^d]$ be any finite-dimensional space of polynomials in $y \in \mathbb{R}^d$ that contains the constants ($1 \in V$) and is closed under spatial translations $y \mapsto y - a$ and a rotation subgroup $K \subseteq O(d)$. (Examples include the full degree-$m$ multipole space $V = \mathcal{P}_m(\mathbb{R}^d)$ with $K = SO(d)$ or $O(d)$, as well as restricted/anisotropic or trace-free polynomial subalgebras closed under translations and $K$.)

The spatial affine group $G_{\text{aff}} = K \ltimes \mathbb{R}^d$ acts linearly on $V$ by
$$(\rho(g)P)(y) = P\!\left(R^{-1}(y - a)\right), \qquad g = (R, a) \in K \ltimes \mathbb{R}^d.$$
This is an exact group representation: for $g_2 g_1 = (R_2 R_1, a_2 + R_2 a_1)$, $\rho(g_2)\rho(g_1) = \rho(g_2 g_1)$. For an infinitesimal element $g = (I + \Omega, \xi)$, the Lie algebra action is
$$(\rho_*(\Omega, \xi) P)(y) = -\big(\Omega^a{}_b y^b + \xi^a\big)\partial_{y^a} P(y),$$
so translation generators act as $-\partial_{y^a}$. Forming the semidirect product $\mathcal{G}_V = (K \ltimes \mathbb{R}^d) \ltimes V$ yields the multipole Lie algebra: commuting a translation with a polynomial shift produces the negative derivative shift, while rotations act by the standard Euler vector field. Time translations commute with these static generators. Constant phases may be compactified modulo $2\pi$ since that lattice is invariant; no compact lattice on higher polynomial coefficients is assumed.

On a $(d+1)$-dimensional spacetime manifold $M$, introduce a nowhere-vanishing clock 1-form $n = n_\mu dx^\mu$, a spatial affine connection $A = (\omega, b)$ (in homogeneous matrix form $\begin{pmatrix}\omega & b \\ 0 & 0\end{pmatrix}$ with $\omega \in \mathfrak{k} \subseteq \mathfrak{so}(d)$ and $b \in \mathbb{R}^d$), and an affine origin field $X \in \mathbb{R}^d$. Under a local frame transformation $g(x) = (R(x), a(x))$:
$$A' = g A g^{-1} - (dg)\,g^{-1} \iff \omega' = R\omega R^{-1} - (dR)R^{-1}, \qquad b' = R b - \omega' a - da,$$
$$X' = R X + a.$$
The spatial soldering 1-form
$$e^a = dX^a + \omega^a{}_c X^c + b^a$$
transforms purely homogeneously under $K$: $e' = R e$. We require the coframe $(n, e^a)$ to be invertible, with dual vector frame $(v^\mu, E^\mu{}_a)$ obeying $v^\mu n_\mu = 1$, $v^\mu e^a_\mu = 0$, $E^\mu{}_a n_\mu = 0$, and $E^\mu{}_a e^b_\mu = \delta^b_a$ (so $v'^\mu = v^\mu$ and $E'^\mu{}_a = (R^{-1})^b{}_a E^\mu{}_b$). If local internal time translations are also desired, write $n = dX^0 + b^0$ with opposite shifts of $X^0, b^0$ by $h$ and $-dh$. Spacetime diffeomorphisms act purely by pullback; arbitrary rotational curvature $R_\omega = d\omega + \omega\wedge\omega$, spatial torsion $T_e = de + \omega\wedge e$, and clock torsion $dn$ are permitted, with no identification between internal gauge translations and diffeomorphisms.

Define the covariant exterior derivative $D = d + \rho_*(A)$ on $V$-valued forms:
$$D P = dP - (\omega^a{}_c y^c + b^a)\partial_{y^a} P.$$
It satisfies the intertwining identity $D'(\rho(g)P) = \rho(g)(D P)$. Its curvature $\mathcal{R} = D^2$ is
$$\mathcal{R} = -\big((R_\omega)^a{}_c y^c + T_b^a\big)\partial_{y^a}, \qquad T_b := db + \omega\wedge b = T_e - R_\omega X.$$
Introducing a $V$-valued phase/compensator multiplet $\Theta \in V$ and a $V$-valued gauge 1-form $B \in \Omega^1(M; V)$ transforming under $(g(x), \lambda(x)) \in \mathcal{G}_V$ as
$$\Theta' = \rho(g)\Theta + \lambda, \qquad B' = \rho(g) B + D'\lambda,$$
group composition $(g_2, \lambda_2)\cdot(g_1, \lambda_1) = (g_2 g_1, \rho(g_2)\lambda_1 + \lambda_2)$ holds identically by $D'\rho(g) = \rho(g)D$. The two combinations
$$U := D\Theta - B, \qquad H := DB - \mathcal{R}\Theta = -DU$$
transform strictly homogeneously under the full local group:
$$U' = \rho(g) U, \qquad H' = \rho(g) H.$$
In $H = DB - \mathcal{R}\Theta$, the curvature term $-\mathcal{R}\Theta$ cancels the entire non-covariant shift $D'^2\lambda = \mathcal{R}'\lambda$ of $DB$, including both rotational curvature $R_\omega$ and spatial torsion $T_e$. Raw $DB$ alone fails to be gauge-covariant whenever $R_\omega \neq 0$ or $T_e \neq 0$.

For any $V$-valued covariant $P$, the origin-shifted polynomial
$$\widehat{P}(y) := P(X + y) = (\rho(I, -X) P)(y)$$
transforms purely under the rotation subgroup $K$:
$$\widehat{P}'(y) = P'(X' + y) = P\!\left(R^{-1}(RX + a + y - a)\right) = \widehat{P}(R^{-1}y).$$
In particular, the shifted curvature operator is $\widehat{\mathcal{R}}(y) = -\big((R_\omega)^a{}_c y^c + T_e^a\big)\partial_{y^a}$, exhibiting $R_\omega$ and $T_e$ directly. Equipping $V$ with the positive-definite $K$-invariant Taylor-jet inner product
$$(\widehat{P}, \widehat{Q}) = \sum_{r=0}^m w_r \sum_{a_1,\ldots,a_r=1}^d \big(\partial_{y^{a_1}}\cdots\partial_{y^{a_r}}\widehat{P}\big)(0)\,\big(\partial_{y^{a_1}}\cdots\partial_{y^{a_r}}\widehat{Q}\big)(0), \qquad w_r > 0,$$
and contracting spacetime indices with the inverse frame metric $g^{\mu\nu} = -v^\mu v^\nu + \delta^{ab} E^\mu{}_a E^\nu{}_b$ (signature $(-,+,\ldots,+)$), the gauge-compensator action
$$S_{\text{gauge}} = \int_M \mathrm{vol}_{(n,e)}\left[-\frac12 (\widehat{U}_\mu, \widehat{U}^\mu) - \frac{1}{4g_B^2}(\widehat{H}_{\mu\nu}, \widehat{H}^{\mu\nu})\right]$$
is strictly invariant under diffeomorphisms and all local $(g, \lambda)$ gauge transformations. Additional $K$-invariant geometric kinetic terms for $(n, e, \omega)$ may be added freely.

---

## 2. Higgs/Stueckelberg structure, unitary gauge, and relation to prior work

Because $\Theta$ shifts by the completely unconstrained local polynomial $\lambda(x) \in V$, we may always fix **unitary gauge** $\Theta(x) = 0$ by choosing $\lambda = -\rho(g)\Theta$. Preserving $\Theta = 0$ forces $\lambda = 0$, which removes **every** polynomial-shift gauge transformation and leaves only local frame transformations $g = (R, a)$. In unitary gauge,
$$U = -B, \qquad H = DB, \qquad S_{\text{gauge}}\big|_{\Theta=0} = \int_M \mathrm{vol}_{(n,e)}\left[-\frac12 (\widehat{B}_\mu, \widehat{B}^\mu) - \frac{1}{4g_B^2}(\widehat{DB}_{\mu\nu}, \widehat{DB}^{\mu\nu})\right],$$
which is a **massive $V$-valued 1-form** with Proca mass term $-\frac12(\widehat{B}_\mu, \widehat{B}^\mu)$. Equivalently, $\Theta$ is a Stueckelberg/Goldstone compensator and $S_{\text{gauge}}$ describes a **Higgs/Stueckelberg phase** rather than an unbroken massless multipole gauge theory on curved space.

This phase structure aligns directly with two foundational analyses of curved-space fracton gauge theory in the charge-dipole case:
- **Peña-Benítez (`arXiv:2107.13884`, Introduction & Sec. III)** gauges the charge-dipole + Euclidean algebra via the coset/Stueckelberg construction $\mathcal{A} = \Omega^{-1}(d + \tilde{\mathcal{A}})\Omega$ with Stueckelberg fields $(z_a, \phi)$. His curvature two-form has fracton components $F_a + z_b R^b{}_a$ and $f + z_a De^a$ (Sec. III), directly parallel to our $H = DB - \mathcal{R}\Theta$, and he concludes that symmetric gauge fields generically become massive on curved backgrounds and require a Stueckelberg field to preserve gauge invariance.
- **Jain & Jensen (`arXiv:2111.03973`, Sec. 3, Eqs. 3.32–3.33)** demonstrate an obstruction to coupling the unbroken flat-space symmetric-tensor Maxwell theory to general curved Aristotelian backgrounds (because the curved dipole field strength $F^\lambda{}_{\mu\nu}$ shifts by curvature and frame-acceleration terms under dipole shifts), and explicitly show that in a **Higgs phase** where a charged scalar $\Phi$ condenses, the curvature-compensated dipole-invariant field strength $\mathcal{F}^\lambda{}_{\mu\nu}$ (Eq. 3.33) yields a diffeomorphism- and dipole-invariant massive/Higgsed curved-space action (Eq. 3.32).

**What this formulation adds (and what remains open):**
1. **Arbitrary finite-dimensional polynomial spaces $V$:** Rather than constructing curvature compensators case-by-case for charge-dipole (`arXiv:2107.13884`) or via recursive higher Aristotelian connections (`arXiv:2111.03973`, Sec. 5), a single finite-dimensional representation $\rho$ packages any translation- and $K$-closed space $V$ (full degree-$m$ multipoles, trace-free or anisotropic subalgebras) into one $V$-valued 1-form $B$, one compensator $\Theta$, and one closed-form covariant field strength $H = DB - \mathcal{R}\Theta = -DU$ that cancels rotational curvature and spatial torsion simultaneously at all orders.
2. **Affine-origin coframe with arbitrary torsion:** Introducing the affine origin $X$ and shifted evaluation $\widehat{P}(y) = P(X+y)$ decouples local internal translations from spacetime diffeomorphisms, accommodating arbitrary spatial and clock torsion ($T_e \neq 0$, $dn \neq 0$) while maintaining a positive-definite $K$-invariant inner product on $V$.
3. **Open problem:** As in `arXiv:2107.13884` and `arXiv:2111.03973`, an unbroken, massless, $\Theta$-free symmetric-tensor gauge sector on general curved manifolds is not achieved here; on curved backgrounds ($\mathcal{R} \neq 0$), removing $\Theta$ breaks gauge invariance of $H$.

---

## 3. Coupling of a generic charged matter field $\phi$ (independent of $\Theta$)

Consider now a **generic complex scalar matter field $\phi(x)$** of monopole charge $q \in \mathbb{R}$, completely independent of the Stueckelberg multiplet $\Theta$.

### 3.1 Gauge transformation and Taylor-jet connection tower

Under a local transformation $(g(x), \lambda(x)) \in \mathcal{G}_V$ with $X' = R X + a$, define the shifted gauge parameter Taylor coefficients at $X'$:
$$\lambda^{(0)} := \lambda(x; X'(x)), \qquad \lambda^{(r)}_{a_1\cdots a_r} := \big(\partial_{y^{a_1}}\cdots\partial_{y^{a_r}}\lambda\big)(x; X'(x)) \quad (r \ge 1).$$
A generic charged scalar transforms by the local phase evaluated at the transformed affine origin:
$$\phi'(x) = \exp\!\big(i q\,\lambda(x; X'(x))\big)\,\phi(x) = e^{i q \lambda^{(0)}(x)}\,\phi(x).$$
Group composition holds identically: for $(g_2, \lambda_2)\cdot(g_1, \lambda_1) = (g_2 g_1, \rho(g_2)\lambda_1 + \lambda_2)$ and $X_2 = R_2 X_1 + a_2$,
$$\lambda_{21}(X_2) = \lambda_1\!\big(R_2^{-1}(X_2 - a_2)\big) + \lambda_2(X_2) = \lambda_1(X_1) + \lambda_2(X_2).$$
In the flat background-preserving limit ($X = 0$, $D\lambda = 0 \implies \lambda(x; y) = P(x+y)$ with $P \in V$), this reduces to the global multipole phase rotation $\phi'(x) = e^{iq P(x)}\phi(x)$.

Next, expand the origin-shifted gauge 1-form $\widehat{B}_\mu(y) = B_\mu(X+y)$ in its Taylor coefficients:
$$\widehat{B}^{(0)}_\mu := B_\mu(X), \qquad \widehat{B}^{(r)}_{\mu, a_1\cdots a_r} := \big(\partial_{y^{a_1}}\cdots\partial_{y^{a_r}} B_\mu\big)(X) \quad (r \ge 1).$$
Differentiating $D'_\mu \lambda = \partial_\mu \lambda - (\omega'^c{}_d y^d + b'^c_\mu)\partial_{y^c}\lambda$ $r$ times in $y$, evaluating at $y = X'$, and substituting the chain-rule identity $\partial_\mu X'^c = e'^c_\mu - (\omega'^c{}_d X'^d + b'^c_\mu)$ cancels $(\omega' X' + b')$ identically at every order $r \ge 0$, giving the exact transformation tower:
$$\widehat{B}'^{(r)}_{\mu, a_1\cdots a_r} = (R^{-1})^{b_1}{}_{a_1}\cdots (R^{-1})^{b_r}{}_{a_r}\,\widehat{B}^{(r)}_{\mu, b_1\cdots b_r} + \big(D^{\omega'}_\mu \lambda^{(r)}\big)_{a_1\cdots a_r} - e'^c_\mu\,\lambda^{(r+1)}_{c a_1\cdots a_r},$$
where $(D^\omega_\mu T)_{a_1\cdots a_r} := \partial_\mu T_{a_1\cdots a_r} - \sum_{s=1}^r \omega^c{}_{a_s,\mu} T_{a_1\cdots c \cdots a_r}$ is the $K$-covariant derivative on lower frame indices (consistent with $\omega' = R\omega R^{-1} - (dR)R^{-1}$). For $V = \mathcal{P}_m(\mathbb{R}^d)$, $\lambda^{(m+1)} \equiv 0$, so the top tier $\widehat{B}^{(m)}_\mu$ transforms as a pure $K$-covariant connection for $\lambda^{(m)}$.

### 3.2 $\Theta$-independent temporal and multipole-covariant spatial derivatives

Define the monopole $U(1)$-covariant derivative of $\phi$ using $\widehat{B}^{(0)}_\mu$ (with **no $\Theta$**):
$$\mathcal{D}_\mu \phi := \big(\partial_\mu - i q\,\widehat{B}^{(0)}_\mu\big)\phi.$$
Using $\widehat{B}'^{(0)}_\mu = \widehat{B}^{(0)}_\mu + \partial_\mu\lambda^{(0)} - e'^c_\mu \lambda^{(1)}_c$, its exact gauge transformation is
$$\mathcal{D}'_\mu \phi' = e^{iq\lambda^{(0)}}\!\left(\mathcal{D}_\mu \phi + i q\, e'^c_\mu \lambda^{(1)}_c\,\phi\right).$$
Projecting along the dual clock vector $v^\mu$ (for which $v^\mu e'^c_\mu = 0$) immediately eliminates the shift term:
$$v^\mu \mathcal{D}'_\mu \phi' = e^{iq\lambda^{(0)}}\!\left(v^\mu \mathcal{D}_\mu \phi\right).$$
Thus the **temporal covariant derivative $v^\mu \mathcal{D}_\mu \phi$ is strictly gauge-covariant without $\Theta$** for any polynomial space $V$ on any curved, torsionful spacetime.

By contrast, the spatial frame derivative $\mathcal{D}_a \phi := E^\mu{}_a \mathcal{D}_\mu \phi$ shifts inhomogeneously:
$$\mathcal{D}'_a \phi' = e^{iq\lambda^{(0)}}\!\left[(R^{-1})^b{}_a \mathcal{D}_b \phi + i q\,\lambda^{(1)}_a\,\phi\right].$$
Consequently, as is standard in fracton field theory (`arXiv:1812.05104`, `arXiv:2111.03973`), un-Higgsed ($\Theta$-independent) spatial couplings of a single charged scalar $\phi$ are built from nonlinear higher-derivative multipole operators. On our curved, torsionful background, define the charge-$rq$, $K$-covariant derivative on any rank-$r$ frame tensor $T_{a_1\cdots a_r}$ by
$$D^{\omega,\text{tot}}_\mu T_{a_1\cdots a_r} := \big(\partial_\mu - i r q\,\widehat{B}^{(0)}_\mu\big) T_{a_1\cdots a_r} - \sum_{s=1}^r \omega^c{}_{a_s,\mu} T_{a_1\cdots c \cdots a_r}.$$
Starting from $\mathcal{D}^{(1)}_a(\phi) := \mathcal{D}_a \phi$, the recursive hierarchy
$$\mathcal{D}^{(r+1)}_{a_0 a_1\cdots a_r}\big(\phi^{\otimes(r+1)}\big) := \phi\, E^\mu{}_{a_0} D^{\omega,\text{tot}}_\mu \mathcal{D}^{(r)}_{a_1\cdots a_r} - r\,(\mathcal{D}_a \phi)_{a=a_0}\,\mathcal{D}^{(r)}_{a_1\cdots a_r} - i q\,\big(E^\mu{}_{a_0}\widehat{B}^{(r)}_{\mu, a_1\cdots a_r}\big)\,\phi^{r+1}$$
cancels all intermediate derivative cross-terms identically (without ever commuting derivatives, so **no torsionless or flatness condition is required!**), yielding at every order $r \ge 1$:
$$\mathcal{D}'^{(r)}_{a_1\cdots a_r} = e^{i r q \lambda^{(0)}}\!\left[(R^{-1})^{b_1}{}_{a_1}\cdots (R^{-1})^{b_r}{}_{a_r}\,\mathcal{D}^{(r)}_{b_1\cdots b_r} + i q\,\lambda^{(r)}_{a_1\cdots a_r}\,\phi^r\right].$$
For $V = \mathcal{P}_m(\mathbb{R}^d)$, since $\lambda^{(m+1)} \equiv 0$, the $(m+1)$-th operator transforms **strictly homogeneously without $\Theta$**:
- **Charge-dipole ($m = 1$):**
  $$\mathcal{D}_{da}(\phi,\phi) := \phi\,E^\mu{}_d D^{\omega,\text{tot}}_\mu \mathcal{D}_a \phi - (\mathcal{D}_d\phi)(\mathcal{D}_a\phi) - i q\,\big(E^\mu{}_d \widehat{B}^{(1)}_{\mu, a}\big)\phi^2,$$
  $$\mathcal{D}'_{da}(\phi',\phi') = e^{2iq\lambda^{(0)}}(R^{-1})^e{}_d (R^{-1})^b{}_a\,\mathcal{D}_{eb}(\phi,\phi).$$
  Both its symmetric part $\mathcal{D}_{(da)}(\phi,\phi)$ and antisymmetric part $\mathcal{D}_{[da]}(\phi,\phi)$ are individually covariant. An invariant curved-space matter action (containing no $\Theta$) is
  $$S_{\text{matter}}^{(m=1)} = \int_M \mathrm{vol}_{(n,e)}\left[\frac{i}{2}\big(\phi^* v^\mu\mathcal{D}_\mu\phi - \text{c.c.}\big) - \kappa_1\,\delta^{ac}\delta^{bd}\mathcal{D}_{(ab)}(\phi,\phi)^*\mathcal{D}_{(cd)}(\phi,\phi) - V(|\phi|^2)\right].$$
- **Quadrupole ($m = 2$):**
  $$\mathcal{D}_{cda}(\phi,\phi,\phi) := \phi\,E^\mu{}_c D^{\omega,\text{tot}}_\mu \mathcal{D}_{da}(\phi,\phi) - 2(\mathcal{D}_c\phi)\,\mathcal{D}_{da}(\phi,\phi) - i q\,\big(E^\mu{}_c \widehat{B}^{(2)}_{\mu, da}\big)\phi^3,$$
  $$\mathcal{D}'_{cda}(\phi',\phi',\phi') = e^{3iq\lambda^{(0)}}(R^{-1})^f{}_c (R^{-1})^e{}_d (R^{-1})^b{}_a\,\mathcal{D}_{feb}(\phi,\phi,\phi),$$
  yielding the strictly invariant curved-space quadrupole matter action (with no $\Theta$):
  $$S_{\text{matter}}^{(m=2)} = \int_M \mathrm{vol}_{(n,e)}\left[\frac{i}{2}\big(\phi^* v^\mu\mathcal{D}_\mu\phi - \text{c.c.}\big) - \kappa_2\,\delta^{ad}\delta^{be}\delta^{cf}\mathcal{D}_{(abc)}(\phi,\phi,\phi)^*\mathcal{D}_{(def)}(\phi,\phi,\phi) - V(|\phi|^2)\right].$$

### 3.3 Comparison with the Higgs-phase linear covariant derivative

If one additionally uses the Stueckelberg multiplet $\Theta$, its first jet $\widehat{\Theta}^{(1)}_a = (\partial_{y^a}\Theta)(X)$ transforms as $\widehat{\Theta}'^{(1)}_a = (R^{-1})^b{}_a \widehat{\Theta}^{(1)}_b + \lambda^{(1)}_a$, so the linear first-order derivative
$$\widetilde{\mathcal{D}}_\mu \phi := \big(\partial_\mu - i q\,\widehat{B}^{(0)}_\mu - i q\,e^a_\mu \widehat{\Theta}^{(1)}_a\big)\phi$$
transforms homogeneously ($\widetilde{\mathcal{D}}'_\mu \phi' = e^{iq\lambda^{(0)}}\widetilde{\mathcal{D}}_\mu \phi$). Because $\widehat{B}^{(0)}_\mu + e^a_\mu \widehat{\Theta}^{(1)}_a = \partial_\mu \widehat{\Theta}^{(0)} - \widehat{U}^{(0)}_\mu$, this is identically the Higgs-dressed covariant derivative
$$\widetilde{\mathcal{D}}_\mu \phi = e^{iq\widehat{\Theta}^{(0)}}\big(\partial_\mu + i q\,\widehat{U}^{(0)}_\mu\big)\big(e^{-iq\widehat{\Theta}^{(0)}}\phi\big),$$
which confirms that linear first-order spatial mobility of a single charged scalar is restored only in the Higgs phase (via $\Theta$), whereas un-Higgsed matter coupling relies on the nonlinear operators $\mathcal{D}^{(m+1)}$ above.

---

## 4. Explicit flat-limit reductions: charge-dipole ($m = 1$) and quadrupole ($m = 2$)

Fix the flat background in gauge $X = 0$ with $n = dt$, $e^i = dx^i$, $\omega = 0$, $b^i = dx^i$ ($i,j,k \in \{1,\ldots,d\}$), so $\widehat{P} = P$, $D_t = \partial_t$, $D_i = \partial_i - \partial_{y^i}$, and the curvature vanishes identically ($\mathcal{R} = 0$). **In this flat limit, $\Theta$ drops completely out of the field strength:**
$$H = DB - \mathcal{R}\Theta = DB,$$
which is strictly gauge-invariant under all local polynomial shifts $\delta B = D\lambda$ without involving $\Theta$. Background-preserving shifts solve $D\lambda = 0$, i.e. $\lambda(x; y) = P(x+y)$ with $P \in V$ on a connected simply connected flat patch.

### 4.1 Charge-dipole case ($m = 1$, $V = \mathcal{P}_1(\mathbb{R}^d)$)

Expand all fields in Taylor components around $y = 0$:
$$\lambda(x; y) = \lambda_0(x) + \lambda_i(x) y^i, \qquad \Theta(x; y) = \theta(x) + \theta_i(x) y^i, \qquad B_\mu(x; y) = B^{(0)}_\mu(x) + B^{(1)}_{\mu, i}(x) y^i.$$
Decompose the spatial $d\times d$ matrix $B^{(1)}_{j, i}$ into its symmetric and antisymmetric parts:
$$A_{ij} := B^{(1)}_{(i, j)} = \tfrac12\big(B^{(1)}_{i,j} + B^{(1)}_{j,i}\big), \qquad C_{ij} := B^{(1)}_{[i, j]} = \tfrac12\big(B^{(1)}_{i,j} - B^{(1)}_{j,i}\big).$$

1. **Gauge transformations** ($\delta\Theta = \lambda$, $\delta B = D\lambda$):
   $$\delta\theta = \lambda_0, \quad \delta\theta_i = \lambda_i, \qquad \delta B^{(0)}_t = \partial_t\lambda_0, \quad \delta B^{(0)}_j = \partial_j\lambda_0 - \lambda_j,$$
   $$\delta B^{(1)}_{t, i} = \partial_t\lambda_i, \qquad \delta B^{(1)}_{j, i} = \partial_j\lambda_i \iff \delta A_{ij} = \partial_{(i}\lambda_{j)}, \quad \delta C_{ij} = \partial_{[i}\lambda_{j]}.$$
2. **Flat-space gauge-invariant field strength $H = DB$** (independent of $\Theta$):
   $$H^{(0)}_{tj} = \partial_t B^{(0)}_j - \partial_j B^{(0)}_t + B^{(1)}_{t, j}, \qquad H^{(0)}_{jk} = \partial_j B^{(0)}_k - \partial_k B^{(0)}_j + 2 C_{jk},$$
   $$H^{(1)}_{tj, i} = \partial_t B^{(1)}_{j, i} - \partial_j B^{(1)}_{t, i}, \qquad H^{(1)}_{jk, i} = \partial_j B^{(1)}_{k, i} - \partial_k B^{(1)}_{j, i}.$$
3. **Reduction to Pretko's symmetric-tensor dipole gauge theory** (matching `arXiv:2107.13884` Sec. III and `arXiv:2111.03973` Sec. 3.2):
   - *Step 1 (Algebraic gauge fixing of $\lambda_j$):* Fix $B^{(0)}_j = 0$, which locks $\lambda_j = \partial_j \lambda_0$. Writing $A_0 := B^{(0)}_t$, the remaining gauge transformations immediately become the standard symmetric-tensor dipole gauge law:
     $$\delta A_0 = \partial_t \lambda_0, \qquad \delta A_{ij} = \partial_i \partial_j \lambda_0, \qquad \delta C_{ij} = 0, \qquad \delta B^{(1)}_{t, i} = \partial_t \partial_i \lambda_0.$$
   - *Step 2 (Eliminating the non-symmetric/algebraic components via $H^{(0)}_{\mu\nu} = 0$):* In this gauge, $H^{(0)}_{tj} = B^{(1)}_{t, j} - \partial_j A_0$ and $H^{(0)}_{jk} = 2 C_{jk}$ are strictly gauge-invariant algebraic fields (analogous to internal-dipole / torsionful components in `arXiv:2111.03973` Sec. 3.2 and `arXiv:2107.13884` Eq. $f = 0$). Imposing the gauge-invariant constraint $H^{(0)}_{\mu\nu} = 0$ (equivalently sending the monopole weight $w_0 \to \infty$ in $H^2$ to integrate them out) solves algebraically for
     $$B^{(1)}_{t, i} = \partial_i A_0, \qquad C_{jk} = 0 \implies B^{(1)}_{j, i} = A_{ij} = A_{ji}.$$
   - *Step 3 (Recovered field strengths, action, and matter coupling):* Substituting into $H^{(1)}$ and $\mathcal{D}_{ij}(\phi, \phi)$ recovers Pretko's flat-space symmetric-tensor Maxwell theory and standard dipole matter coupling identically:
     $$E_{ij} := H^{(1)}_{tj, i} = \partial_t A_{ij} - \partial_i \partial_j A_0, \qquad B_{jki} := H^{(1)}_{jk, i} = \partial_j A_{ki} - \partial_k A_{ji},$$
     $$-\frac{1}{4g_B^2}(\widehat{H}_{\mu\nu}, \widehat{H}^{\mu\nu})\Big|_{H^{(0)}=0,\, w_1=1} = \frac{1}{2g_B^2}\left(E_{ij}E^{ij} - \frac12 B_{jki}B^{jki}\right),$$
     $$\mathcal{D}_t \phi = (\partial_t - iq A_0)\phi, \qquad \mathcal{D}_{ij}(\phi,\phi) = \phi\,\partial_i\partial_j\phi - \partial_i\phi\,\partial_j\phi - iq\,A_{ij}\,\phi^2.$$
4. **Precise difference of the full Higgsed action:**
   In our full action $S_{\text{gauge}}$, $-\frac12(\widehat{U}_\mu, \widehat{U}^\mu)$ expands in flat space as
   $$-\frac12(U_\mu, U^\mu) = \frac{w_0}{2}\Big[(\partial_t\theta - B^{(0)}_t)^2 - (\partial_j\theta - \theta_j - B^{(0)}_j)^2\Big] + \frac{w_1}{2}\Big[(\partial_t\theta_i - B^{(1)}_{t,i})^2 - (\partial_j\theta_i - B^{(1)}_{j,i})^2\Big].$$
   In unitary gauge ($\theta = \theta_i = 0$), this adds explicit Proca masses for every component of $B_\mu$. Equivalently, in $B^{(0)}_j = 0$ gauge with the inverse-Higgs relation $U^{(0)}_j = 0 \implies \theta_j = \partial_j\theta$, the spatial dipole component becomes $U^{(1)}_{j, i} = \partial_i\partial_j\theta - A_{ij} - C_{ij}$, giving a Higgs/Stueckelberg mass $-\frac{w_1}{2}(\partial_i\partial_j\theta - A_{ij})^2$ for $A_{ij}$ alongside the Goldstone kinetic term. In flat space ($\mathcal{R} = 0$), one may consistently drop $-\frac12(U_\mu, U^\mu)$ to obtain the unbroken massless tensor gauge theory above; on a general curved manifold ($\mathcal{R} \neq 0$), $\Theta$ cannot be dropped because $H = DB - \mathcal{R}\Theta$ requires it for gauge invariance.

### 4.2 Quadrupole case ($m = 2$, $V = \mathcal{P}_2(\mathbb{R}^d)$)

Expand all fields around $y = 0$ with symmetric second-order coefficients ($\lambda_{ij} = \lambda_{ji}$, $\theta_{ij} = \theta_{ji}$, $B^{(2)}_{\mu, ij} = B^{(2)}_{\mu, ji}$):
$$\lambda(x; y) = \lambda_0 + \lambda_i y^i + \tfrac12 \lambda_{ij} y^i y^j, \qquad \Theta(x; y) = \theta + \theta_i y^i + \tfrac12 \theta_{ij} y^i y^j,$$
$$B_\mu(x; y) = B^{(0)}_\mu + B^{(1)}_{\mu, i} y^i + \tfrac12 B^{(2)}_{\mu, ij} y^i y^j.$$
Decompose $B^{(2)}_{k, ij}$ into its totally symmetric rank-3 part and its mixed-symmetry (hook) remainder:
$$A_{kij} := B^{(2)}_{(k, ij)} = \tfrac13\big(B^{(2)}_{k,ij} + B^{(2)}_{i,jk} + B^{(2)}_{j,ki}\big), \qquad M_{k, ij} := B^{(2)}_{k, ij} - A_{kij} \quad \big(M_{(k,ij)} = 0\big).$$

1. **Gauge transformations** ($\delta\Theta = \lambda$, $\delta B = D\lambda$):
   $$\delta B^{(0)}_t = \partial_t\lambda_0, \qquad \delta B^{(0)}_k = \partial_k\lambda_0 - \lambda_k,$$
   $$\delta B^{(1)}_{t, i} = \partial_t\lambda_i, \qquad \delta B^{(1)}_{k, i} = \partial_k\lambda_i - \lambda_{ki},$$
   $$\delta B^{(2)}_{t, ij} = \partial_t\lambda_{ij}, \qquad \delta B^{(2)}_{k, ij} = \partial_k\lambda_{ij}.$$
2. **Flat-space gauge-invariant field strength $H = DB$** (independent of $\Theta$):
   - Monopole tier: $H^{(0)}_{tk} = \partial_t B^{(0)}_k - \partial_k B^{(0)}_t + B^{(1)}_{t, k}$, $H^{(0)}_{kl} = \partial_k B^{(0)}_l - \partial_l B^{(0)}_k + 2 B^{(1)}_{[k, l]}$.
   - Dipole tier: $H^{(1)}_{tk, i} = \partial_t B^{(1)}_{k, i} - \partial_k B^{(1)}_{t, i} + B^{(2)}_{t, ki}$, $H^{(1)}_{kl, i} = \partial_k B^{(1)}_{l, i} - \partial_l B^{(1)}_{k, i} + B^{(2)}_{k, li} - B^{(2)}_{l, ki}$.
   - Quadrupole tier: $H^{(2)}_{tk, ij} = \partial_t B^{(2)}_{k, ij} - \partial_k B^{(2)}_{t, ij}$, $H^{(2)}_{kl, ij} = \partial_k B^{(2)}_{l, ij} - \partial_l B^{(2)}_{k, ij}$.
3. **Reduction to the standard rank-3 symmetric-tensor quadrupole gauge theory:**
   - *Step 1 (Two-stage algebraic gauge fixing of $\lambda_k$ and $\lambda_{ki}$):* First fix $B^{(0)}_k = 0 \implies \lambda_k = \partial_k\lambda_0$. Next, since $\delta B^{(1)}_{(k,i)} = \partial_k\partial_i\lambda_0 - \lambda_{ki}$, algebraically fix the symmetric spatial dipole potential $B^{(1)}_{(k,i)} = 0 \implies \lambda_{ki} = \partial_k\partial_i\lambda_0$. Setting $A_0 := B^{(0)}_t$, the remaining gauge transformations immediately become the standard rank-3 symmetric-tensor quadrupole gauge law:
     $$\delta A_0 = \partial_t\lambda_0, \qquad \delta A_{ijk} = \partial_i\partial_j\partial_k\lambda_0, \qquad \delta B^{(1)}_{[k,i]} = 0, \qquad \delta M_{k,ij} = 0.$$
   - *Step 2 (Lower-tier zero-curvature constraints $H^{(0)} = 0$ and $H^{(1)} = 0$):* Imposing the gauge-invariant constraints $H^{(0)}_{\mu\nu} = 0$ and $H^{(1)}_{\mu\nu, i} = 0$ yields in sequence:
     - $H^{(0)}_{kl} = 0 \implies B^{(1)}_{[k,l]} = 0$, hence the entire spatial dipole tensor vanishes: $B^{(1)}_{k,i} = 0$;
     - $H^{(0)}_{tk} = 0 \implies B^{(1)}_{t, k} = \partial_k A_0$;
     - $H^{(1)}_{tk, i} = 0 \implies B^{(2)}_{t, ki} = \partial_k B^{(1)}_{t, i} = \partial_k\partial_i A_0$ (automatically symmetric in $(k,i)$);
     - $H^{(1)}_{kl, i} = 0 \implies B^{(2)}_{k, li} = B^{(2)}_{l, ki}$; combined with symmetry in $(l, i)$, this forces $B^{(2)}_{k, ij}$ to be **totally symmetric**, i.e. $M_{k,ij} = 0$ and $B^{(2)}_{k,ij} = A_{kij}$.
   - *Step 3 (Recovered quadrupole field strengths and matter coupling):* Substituting into $H^{(2)}$ and $\mathcal{D}_{ijk}(\phi,\phi,\phi)$ yields the standard rank-3 symmetric-tensor quadrupole electric/magnetic fields and matter derivative (cf. `arXiv:2111.03973`, Sec. 5.1):
     $$E_{ijk} := H^{(2)}_{tk, ij} = \partial_t A_{ijk} - \partial_i\partial_j\partial_k A_0, \qquad B_{kl, ij} := H^{(2)}_{kl, ij} = \partial_k A_{lij} - \partial_l A_{kij},$$
     $$\mathcal{D}_{ijk}(\phi,\phi,\phi) = \phi^2\partial_i\partial_j\partial_k\phi - 3\phi\,\partial_{(i}\phi\,\partial_j\partial_{k)}\phi + 2\partial_i\phi\,\partial_j\phi\,\partial_k\phi - iq\,A_{ijk}\,\phi^3.$$
4. **Difference of the full Higgsed action:** As in the dipole case, keeping $-\frac12(U_\mu, U^\mu)$ introduces Proca/Stueckelberg masses for all tiers of $B_\mu$; imposing the inverse-Higgs conditions $U^{(0)}_k = 0$ and $U^{(1)}_{(k,i)} = 0$ in the reduced gauge gives $\theta_k = \partial_k\theta$, $\theta_{ki} = \partial_k\partial_i\theta$, and $U^{(2)}_{k,ij} = \partial_k\partial_i\partial_j\theta - A_{kij} - M_{k,ij}$. Dropping $U^2$ and setting $H^{(0)} = H^{(1)} = 0$ recovers the massless rank-3 quadrupole gauge theory in flat space ($\mathcal{R} = 0$), whereas on a general curved manifold ($\mathcal{R} \neq 0$) $\Theta$ remains essential in $H = DB - \mathcal{R}\Theta$.

---

## 5. Verification summary (`check.py`)

The accompanying script `check.py` (exact output in `check_output.txt`) verifies all identities above in three parts:
1. **Exact integer polynomial checks** (degrees $m = 1,\ldots,9$): translation group law, derivative commutation, and exact torsional curvature cancellation $D^2\lambda = \mathcal{R}\lambda$.
2. **Exact 4th-order multivariate Taylor-jet checks on a generic $(3+1)$D curved, torsionful background** ($|R_\omega| \approx 0.76$, $|T_e| \approx 0.94$, $|dn| \approx 0.23$) under finite non-Abelian $SO(3)\ltimes\mathbb{R}^3$ and polynomial-shift transformations $(g, \lambda)$ for both $m=1$ (dipole) and $m=2$ (quadrupole): group composition, $e' = Re$, covariance of $U$ and $H = DB - \mathcal{R}\Theta = -DU$ (to $\le 1.8\times 10^{-15}$, while raw $DB$ fails by $0.27\text{–}0.34$), invariance of the action densities $(\widehat{U}_\mu, \widehat{U}^\mu)$ and $(\widehat{H}_{\mu\nu}, \widehat{H}^{\mu\nu})$, unitary gauge $\Theta = 0$, and exact covariance of the $\Theta$-independent generic charged matter couplings $v^\mu\mathcal{D}_\mu\phi$, $\mathcal{D}_{da}(\phi,\phi)$ ($m=1$, error $2.59\times 10^{-15}$), $\mathcal{D}_{cda}(\phi,\phi,\phi)$ ($m=2$, error $2.80\times 10^{-15}$), invariant matter Lagrangians, and the Higgs-phase linear derivative $\widetilde{\mathcal{D}}_\mu\phi$.
3. **Explicit flat-limit reductions in $d = 3$** for both charge-dipole ($m = 1$) and quadrupole ($m = 2$): component gauge variations, $\Theta$-free invariance of $H = DB$, algebraic gauge fixing + lower-tier curvature constraints reproducing Pretko's $(A_0, A_{ij})$ and quadrupole $(A_0, A_{ijk})$ gauge transformations, electric/magnetic field strengths, matter couplings, and inverse-Higgs Stueckelberg relations to machine precision ($\le 8.0\times 10^{-16}$).

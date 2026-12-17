# Global Rigidity, Ellipsoidal Obstacle Positivity, and Rotational Obstructions for the Double-Eigenvalue Strong Eshelby Problem (PC-90197)

## Executive Summary & Relation to Prior Work

We study Physics Commons open problem **PC-90197** (GitHub Issue `#2021`; Open Problems in Mechanics `EL01-R1`): let $\Omega \subset \mathbb{R}^3$ be a bounded, connected open set with Lipschitz boundary embedded in an infinite homogeneous isotropic linear elastic medium with Lamé moduli $\mu > 0$, $3\lambda + 2\mu > 0$, subjected to a single constant eigenstress with a double eigenvalue,
$$
S = a I + d\, e e^T, \qquad |e| = 1, \qquad a, d \in \mathbb{R}, \quad d \ne 0.
$$
Let $u$ be the unique decaying finite-energy solution ($u \in L^6(\mathbb{R}^3)$, $\nabla u \in L^2(\mathbb{R}^3)$) to
$$
\operatorname{div}\!\big(2\mu\varepsilon(u) + \lambda(\operatorname{div} u) I - \chi_\Omega S\big) = 0 \qquad \text{in } \mathcal{D}'(\mathbb{R}^3).
$$
Does constancy of $\varepsilon(u)$ almost everywhere in $\Omega$ force $\Omega$ to be an ellipsoid?

### Positioning Relative to Prior Literature (`#2021`, `#2398`, Yuan–Huang–Wang 2023)

Define the dimensionless stress-material ratio $t := \frac{a\mu}{(\lambda+\mu)d} \in \mathbb{R}$ and $\beta := \frac{\lambda+\mu}{\lambda+2\mu} \in (0, 1)$.

- **Yuan, Huang, and Wang (2022/2023)** [arXiv:2203.00365v1, Theorems 3.1–3.3] obtained a necessary condition for convex inclusions, rigidity under two linearly independent isotropic elastic tensors simultaneously, and an ellipsoid-matched global rigidity theorem (Theorem 3.3) valid **only** when $E \supset \Omega$, $a$ and $a+d$ share the same sign, and $(\lambda, \mu)$ are tuned to a single material ratio ($\gamma = 0, \eta = 2$, corresponding to the single point $t = \tfrac{1}{2}$ and one Poisson ratio).
- **Proposal `#2021`** established local $C^7$ radial rigidity at the sphere for all $t$, local rigidity near arbitrary ellipsoids outside a countable set in $(0, 1)$, and a global rotation theorem under three simultaneous extra assumptions: $t \notin (0, 1)$, centered second moment matrix rotationally symmetric about $e$, and the open interior $\Omega$ meeting the centroid axis.
- **Partial solution `#2398`** proved sharp local $C^4$ quantitative stability near all aligned spheroids and a full-measure residual set of ellipsoids, explicitly leaving open **all global rigidity questions** for general bounded connected Lipschitz inclusions without smallness assumptions.

This work establishes a **partial result** advancing the **global (non-local)** regime left completely open by `#2398`, together with a concise complementary analytic obstruction for spheroids and unaligned ellipsoids:

1. **Theorem 1 (Global Ellipsoid-Matched Rigidity for $t \in (-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$):** Removes all three extra restrictions of Yuan–Huang–Wang Theorem 3.3 ($E \supset \Omega$, same sign of eigenstress eigenvalues, and the single tuned elastic tensor). For *every* bounded connected Lipschitz domain $\Omega$, *every* admissible $(\lambda, \mu)$, and *every* $t \in (-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$, if $\nabla u_\Omega|_\Omega = \nabla u_E|_E$ matches any ellipsoid $E$ (or $\varepsilon(u_\Omega)|_\Omega = \varepsilon(u_E)|_E$ with matched horizontal Eshelby rotation), then $\Omega$ is a homothetic copy of $E$. The proof uses minimal enclosing homothetic ellipsoid KKT normal balancing and a globally continuous fixed-sign gradient kernel identity, whose sign range $(-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$ we also prove sharp.
2. **Theorem 2 (Exact Global Ellipsoidal Exterior Positivity, Virial Identity, and Variational Obstacle Rigidity for ALL $t \notin (0, 1)$):** We derive an exact manifestly positive integral representation of $P_E^{(e)} - Q_{P^{(e)}, E} > 0$ outside *every* triaxial and arbitrarily tilted ellipsoid $E \subset \mathbb{R}^3$, and prove via the orthogonal decomposition $N_E - P_E^{(e)} = P_E^{(e^{(1)})} + P_E^{(e^{(2)})}$ that $W_E > Q_{W,E}$ on $\mathbb{R}^3 \setminus \overline{E}$ for all $t \le 0$ and $W_E < Q_{W,E}$ for all $t \ge 1$. Combined with a distributional virial identity valid for all bounded measurable sets, this yields global variational uniqueness and equal-volume energy-comparison rigidity across the *entire* definite-sign range $t \in (-\infty, 0] \cup [1, +\infty)$—bridging the gap $(-1, 0]$ of Theorem 1 without requiring $\nabla \partial_3 N$ matching.
3. **Theorem 3 (Shifted-Axis Rotational Energy Identity, Observable Field-Symmetry Rigidity, and Toroidal Obstruction Structure):** Optimizing the rotational Fourier energy over all shifted vertical axes $L_p = (x_1 - p_1)\partial_2 - (x_2 - p_2)\partial_1$ produces an exact universal global moment-Hessian-center inequality for all $t \notin (0, 1)$ without any symmetry assumption on $\Omega$. As immediate corollaries: (a) global axisymmetry is forced by an *observable interior field condition* ($H$ commuting with axial rotations, requiring zero knowledge of $\Omega$'s moments) or by a weaker trace-pairing sign condition; (b) the axis-intersection hypothesis of `#2021` weakens from the open interior $\Omega$ to even a single boundary point in $\overline{\Omega}$; and (c) in the remaining toroidal case ($\overline{\Omega} \cap \{r=0\} = \emptyset$), the logarithmic coefficient in $N_\Omega$ is strictly positive ($C_0 = \frac{1+\alpha}{2} r_*^2 > 0$), non-ellipsoidal toroidal solutions to $\nabla(\partial_3 N_\Omega) = \text{const}$ genuinely exist via the classical Newtonian obstacle problem, and thin circular-section tori fail $D^2 W_\Omega = \text{const}$ explicitly at $O(1)$ for $t \ne \tfrac{1}{4}$ and at $O(1/R)$ for $t = \tfrac{1}{4}$ with exact cubic residual $W_1^{\text{cub}} = -\frac{1}{192} u^3 + \frac{1}{64} u z^2$.
4. **Theorem 4 (Complementary Analytic Proofs):** Independent of `#2398`'s tridiagonal resolvent method, we give an elementary 8-line Legendre-ODE Wronskian proof of strict positivity of the second-order spheroidal obstruction determinant $\Delta_L(c) > 0$ for all aspect ratios $c > 0$ and all $L \ge 3$, and derive via a projective physical-frequency-sphere transform the $t$-independent resonance obstruction $\Pi_{\le j-1}(\hat{p}_3^3 \Phi) = 0$.

All symbolic identities, high-precision (50-digit) Legendre Wronskian checks, 3D quadrature comparisons, and negative controls are independently verified in [verify_all.py](verify_all.py) (output in [verification_output.txt](verification_output.txt)).

---

## 1. Exact Potential Formulation, Gradient vs. Strain, and Global $P$–$N$ Identity

Rotate and translate coordinates so that $e = e_3 = (0, 0, 1)^T$, giving $S = \operatorname{diag}(a, a, a + d)$ with $d \ne 0$. Set
$$
\beta := \frac{\lambda + \mu}{\lambda + 2\mu} \in (0, 1), \qquad t := \frac{a\mu}{(\lambda + \mu) d} \in \mathbb{R}.
$$
(Positivity of isotropic elasticity $\mu > 0$, $3\lambda + 2\mu > 0$ implies $\lambda + \mu > \frac{1}{3}\mu > 0$ and $\lambda + 2\mu > \frac{4}{3}\mu > 0$, hence $0 < \beta < 1$.)

For any bounded measurable set $D \subset \mathbb{R}^3$, define the positive Newtonian potential $N_D$, the axial biharmonic potential $P_D$, and the combined potential $W_D$:
$$
N_D(x) := \int_D K_N(x - y)\,dy, \qquad K_N(z) := \frac{1}{4\pi |z|},
$$
$$
P_D(x) := \int_D K_P(x - y)\,dy, \qquad K_P(z) := \partial_{z_3}^2\!\left(\frac{|z|}{8\pi}\right) = \frac{1}{8\pi}\!\left(\frac{1}{|z|} - \frac{z_3^2}{|z|^3}\right) = \frac{z_1^2 + z_2^2}{8\pi |z|^3},
$$
$$
W_D(x) := P_D(x) - t N_D(x) = \int_D K_W(x - y)\,dy, \qquad K_W(z) := K_P(z) - t K_N(z) = \frac{1}{8\pi |z|}\!\left(1 - 2t - \frac{z_3^2}{|z|^2}\right).
$$
Under the Fourier convention $\widehat{f}(\xi) = \int_{\mathbb{R}^3} f(x) e^{-i x \cdot \xi}\,dx$ (so $\partial_j \mapsto i\xi_j$),
$$
\widehat{N_D}(\xi) = \frac{\widehat{\chi_D}(\xi)}{|\xi|^2}, \qquad \widehat{P_D}(\xi) = \frac{\xi_3^2}{|\xi|^4}\widehat{\chi_D}(\xi), \qquad \widehat{W_D}(\xi) = m_t(\xi)\widehat{\chi_D}(\xi),
$$
where
$$
m_t(\xi) := \frac{1}{|\xi|^2}\!\left(\frac{\xi_3^2}{|\xi|^2} - t\right) = \frac{(1 - t)\xi_3^2 - t(\xi_1^2 + \xi_2^2)}{|\xi|^4}.
$$
In distributions on $\mathbb{R}^3$, $-\Delta N_D = \chi_D$, $\Delta P_D = \partial_{33} N_D$, and $\Delta W_D = \partial_{33} N_D + t\chi_D$.

### Lemma 1.1 (Exact Field Reduction and Strain-Rotation Decomposition)
Let $\Omega \subset \mathbb{R}^3$ be a bounded, connected open set with Lipschitz boundary.
1. The unique decaying finite-energy solution $u \in L^6(\mathbb{R}^3)$, $\nabla u \in L^2(\mathbb{R}^3)$ to $\operatorname{div}(2\mu\varepsilon(u) + \lambda(\operatorname{div} u)I - \chi_\Omega S) = 0$ is given globally on $\mathbb{R}^3$ by
   $$
   \mu u = \beta d \nabla W_\Omega - d e_3 \partial_3 N_\Omega.
   $$
2. The symmetric strain $\varepsilon(u)$ is constant almost everywhere in $\Omega$ if and only if both $\nabla(\partial_3 N_\Omega) = \alpha = (\alpha_1, \alpha_2, \alpha_3)^T$ and $D^2 W_\Omega = H$ (symmetric) are constant in $\Omega$. In that event, $\operatorname{tr}(H) = \alpha_3 + t$ and $-1 < \alpha_3 < 0$.
3. Inside $\Omega$, the full displacement gradient $\nabla u = \varepsilon(u) + \omega(u)$ (with $(\nabla u)_{ij} = \partial_j u_i$, $\omega(u) = \tfrac{1}{2}(\nabla u - \nabla u^T)$) satisfies
   $$
   \mu\, \partial_j u_i = \beta d H_{ij} - d \delta_{i3} \alpha_j,
   $$
   so the skew-symmetric Eshelby rotation tensor $\omega(u)$ inside $\Omega$ has components
   $$
   \omega_{12} = 0, \qquad \omega_{31} = -\omega_{13} = -\frac{d}{2\mu}\alpha_1, \qquad \omega_{32} = -\omega_{23} = -\frac{d}{2\mu}\alpha_2.
   $$

*Proof.* Under $\partial_j \mapsto i\xi_j$, the Navier symbol is $B(\xi) = \mu|\xi|^2 I + (\lambda+\mu)\xi\xi^T$, whose inverse is $B(\xi)^{-1} = \frac{1}{\mu|\xi|^2}\big(I - \beta \frac{\xi\xi^T}{|\xi|^2}\big)$. Applying $-i B(\xi)^{-1} S\xi \widehat{\chi_\Omega}$ with $S\xi = a\xi + d\xi_3 e_3$ yields
$$
\mu \widehat{u}(\xi) = -i\frac{a(1-\beta)\xi + d\xi_3 e_3 - \beta d \frac{\xi_3^2}{|\xi|^2}\xi}{|\xi|^2}\widehat{\chi_\Omega}(\xi) = i\xi \beta d m_t(\xi)\widehat{\chi_\Omega}(\xi) - i\xi_3 d e_3 \frac{\widehat{\chi_\Omega}(\xi)}{|\xi|^2},
$$
since $a(1-\beta) = a\frac{\mu}{\lambda+2\mu} = \beta \frac{a\mu}{\lambda+\mu} = \beta d t$. Since $u \in \dot{H}^1(\mathbb{R}^3) \hookrightarrow L^6(\mathbb{R}^3)$ by Hardy–Littlewood–Sobolev / Sobolev embedding and the Navier symbol is strictly positive definite, this is the unique finite-energy solution (compare `#2021` `fields.md` and Yuan–Huang–Wang [2023, §§2–3]).

On the connected open set $\Omega$, constancy of $\varepsilon(u)$ implies $\partial_{jk} u_i = \partial_j \varepsilon_{ik} + \partial_k \varepsilon_{ij} - \partial_i \varepsilon_{jk} = 0$ in $\mathcal{D}'(\Omega)$, hence $\nabla u$ is constant in $\Omega$. Then $\partial_{j3} N_\Omega = \frac{\mu}{d}(\partial_3 u_j - \partial_j u_3) = \text{const}$ for $j=1,2$, and taking the divergence gives $\mu\operatorname{div} u = d[(\beta-1)\partial_{33} N_\Omega + \beta t]$ in $\Omega$; since $\beta \in (0, 1)$, $\partial_{33} N_\Omega = \alpha_3$ is constant. By Plancherel,
$$
\alpha_3 |\Omega| = \int_\Omega \partial_{33} N_\Omega\,dx = -(2\pi)^{-3}\int_{\mathbb{R}^3} \frac{\xi_3^2}{|\xi|^2}|\widehat{\chi_\Omega}(\xi)|^2\,d\xi.
$$
Because $\widehat{\chi_\Omega}$ is entire (Paley–Wiener) and nonzero, $0 < \int \frac{\xi_3^2}{|\xi|^2}|\widehat{\chi_\Omega}|^2 < \int |\widehat{\chi_\Omega}|^2 = (2\pi)^3|\Omega|$, giving $-1 < \alpha_3 < 0$. Finally, $\beta d H_{ij} = \mu \partial_j u_i + d \delta_{i3}\alpha_j$ shows $D^2 W_\Omega = H$ is constant with $\operatorname{tr}(H) = \Delta W_\Omega|_\Omega = \alpha_3 + t$, and the skew part of $\mu \nabla u$ equals $-\frac{d}{2}(e_3\alpha^T - \alpha e_3^T)$. $\square$

> **Remark 1.1 (Subtlety in Matching $\nabla u$ vs. $\varepsilon(u)$):** Notice that matching the 6 symmetric strain components $\varepsilon(u_\Omega)|_\Omega = \varepsilon(u_E)|_E$ fixes $H_{11}, H_{22}, H_{12}, H_{33}, \alpha_3$ uniquely, as well as the two combinations $\beta H_{j3} - \frac{1}{2}\alpha_j$ ($j=1,2$), but leaves the two horizontal Eshelby rotation components $\omega_{3j} = -\frac{d}{2\mu}\alpha_j$ ($j=1,2$) free unless either $\nabla u_\Omega|_\Omega = \nabla u_E|_E$ (which is precisely the condition used in Yuan–Huang–Wang [2023, eqs. (7) and (63)]) or both inclusions have matching horizontal Eshelby rotations (e.g., $\alpha_1 = \alpha_2 = 0$).

### Lemma 1.2 (Global $P$–$N$ Identity and Continuity of Gradients)
Let $D \subset \mathbb{R}^3$ be any bounded measurable set.
1. Define $N_D^{(z)}(x) := \frac{1}{4\pi}\int_D \frac{y_3}{|x - y|}\,dy$. Then globally on $\mathbb{R}^3$,
   $$
   2 P_D(x) = N_D(x) + x_3 \partial_3 N_D(x) - \partial_3 N_D^{(z)}(x).
   $$
2. Both $N_D$ and $P_D$ belong to $W^{2,p}_{\mathrm{loc}}(\mathbb{R}^3) \cap C^{1,\gamma}(\mathbb{R}^3)$ for every $p \in (1, \infty)$ and $\gamma \in (0, 1)$, and their classical gradients are given at **every** $x \in \mathbb{R}^3$ (including every boundary point $x \in \partial D$, with no jump or principal-value term) by the absolutely convergent Lebesgue integrals
   $$
   \nabla N_D(x) = \int_D \nabla K_N(x - y)\,dy, \qquad \nabla P_D(x) = \int_D \nabla K_P(x - y)\,dy.
   $$

*Proof.* For $z = x - y \ne 0$, $\partial_{x_3}(|x-y|^{-1}) = -(x_3 - y_3)|x-y|^{-3}$, so $(x_3 - y_3)\partial_{x_3} K_N(x-y) = -\frac{(x_3-y_3)^2}{4\pi |x-y|^3} = 2 K_P(x-y) - K_N(x-y)$; integrating over $y \in D$ yields (1). For (2), the kernels $K_N, K_P$ are smooth away from $0$ and homogeneous of degree $-1$, so their gradients $\nabla K_N, \nabla K_P$ are homogeneous of degree $-2$ and satisfy $|\nabla K_N(z)|, |\nabla K_P(z)| \le C|z|^{-2} \in L^1_{\mathrm{loc}}(\mathbb{R}^3)$. Splitting $K = K\eta_\delta + K(1 - \eta_\delta)$ with a smooth cutoff $\eta_\delta$ supported in $B_\delta(0)$ shows $\int_D \nabla K(x-y)\,dy$ is uniformly approximated by $C^\infty$ convolutions (error $\le \|\chi_D\|_\infty \int_{|z|<\delta} |\nabla K(z)|\,dz = O(\delta)$), hence is continuous everywhere on $\mathbb{R}^3$ and coincides with the distributional gradient of $K * \chi_D$. Finally, $\widehat{D^2 N_D}, \widehat{D^2 P_D}$ are smooth homogeneous degree-$0$ multipliers applied to $\widehat{\chi_D} \in L^p$, so Calderón–Zygmund theory gives $N_D, P_D \in W^{2,p}_{\mathrm{loc}}(\mathbb{R}^3) \hookrightarrow C^{1,\gamma}(\mathbb{R}^3)$ for all $p > 3$. $\square$

---

## 2. Theorem 1: Global Ellipsoid-Matched Rigidity for $t \in (-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$

### Theorem 1 (Global Ellipsoid-Matched Rigidity Across Two Unbounded Regimes)
Let $\Omega \subset \mathbb{R}^3$ be a bounded, connected open set with Lipschitz boundary. Fix any $\mu > 0$, $3\lambda + 2\mu > 0$, and $S = a I + d\, e e^T$ ($|e| = 1$, $d \ne 0$) such that
$$
t = \frac{a\mu}{(\lambda + \mu)d} \in (-\infty, -1] \cup \left[\tfrac{1}{2}, +\infty\right).
$$
Suppose there exists a nondegenerate ellipsoid $E \subset \mathbb{R}^3$ whose induced interior displacement gradient matches that of $\Omega$:
$$
\nabla u_\Omega\big|_\Omega = \nabla u_E\big|_E
$$
(equivalently, $\varepsilon(u_\Omega)|_\Omega = \varepsilon(u_E)|_E$ and $\omega(u_\Omega)|_\Omega = \omega(u_E)|_E$, which holds automatically from $\varepsilon(u_\Omega)|_\Omega = \varepsilon(u_E)|_E$ whenever both inclusions have zero horizontal Eshelby rotation, e.g., $e$ is a principal axis of $E$ and $\partial_{13} N_\Omega = \partial_{23} N_\Omega = 0$). Then $\Omega$ is a homothetic copy (translation and positive dilation) of $E$; in particular, $\Omega$ is an ellipsoid.

No assumption of convexity, simple connectivity, $E \supset \Omega$, center matching, $C^1$ boundary regularity, or sign agreement of the eigenvalues of $S$ is required.

### Lemma 2.1 (Minimal Enclosing Homothetic Ellipsoid KKT Balancing)
Let $\Omega \subset \mathbb{R}^3$ be a nonempty bounded open set and let $E = \{y \in \mathbb{R}^3 : y^T M y < 1\}$ ($M \in \mathbb{R}^{3\times 3}$ symmetric positive definite) be a centered ellipsoid. There exists a minimal scale $s^* > 0$ and center $x_0^* \in \mathbb{R}^3$ such that $\overline{\Omega} \subset \overline{E^*}$ where $E^* := x_0^* + s^* E$. Moreover, the contact set $\mathcal{C} := \partial E^* \cap \partial\Omega$ contains $m \in \{2, 3, 4\}$ points $Q^{(1)}, \dots, Q^{(m)}$ with strictly positive weights $\theta_1, \dots, \theta_m > 0$, $\sum_{k=1}^m \theta_k = 1$, such that the outward unit normals $n(Q^{(k)})$ to $\partial E^*$ satisfy
$$
\sum_{k=1}^m \theta_k n(Q^{(k)}) = 0.
$$

*Proof.* Because $\overline{\Omega}$ is compact and has nonempty interior, the feasible set $\{(x_0, s) \in \mathbb{R}^3 \times (0, \infty) : \overline{\Omega} \subset \overline{x_0 + s E}\}$ is closed, nonempty, and satisfies $s \ge c_0 > 0$ and $|x_0| \le R_0 + C_0 s$. Hence a minimizer $(x_0^*, s^*)$ exists. Put $E^* = x_0^* + s^* E$ and $\rho(x) := (x - x_0^*)^T M (x - x_0^*) - (s^*)^2$, so $\overline{E^*} = \{\rho \le 0\}$ and $\nabla\rho(Q) = 2 M (Q - x_0^*)$ is a strictly positive multiple of the outward unit normal $n(Q)$ at every $Q \in \partial E^*$. The contact set $\mathcal{C} = \partial E^* \cap \overline{\Omega} = \partial E^* \cap \partial\Omega$ is compact and nonempty (else $\rho < 0$ on $\overline{\Omega}$ and $s^*$ could be reduced).

Suppose for contradiction that $0 \notin K := \operatorname{conv}\{n(Q) : Q \in \mathcal{C}\}$. Since $\mathcal{C}$ is compact and $n$ is continuous, $K$ is compact and convex. By Hahn–Banach hyperplane separation, there exist a unit vector $v \in \mathbb{R}^3$ and $\delta > 0$ such that $v \cdot n(Q) \ge \delta$ for all $Q \in \mathcal{C}$. Since $|\nabla \rho(Q)| \ge c_1 > 0$ on $\partial E^*$, we have $2 v^T M (Q - x_0^*) = |\nabla\rho(Q)|(v \cdot n(Q)) \ge c_1 \delta > 0$ for all $Q \in \mathcal{C}$. By continuity, $2 v^T M(x - x_0^*) \ge \frac{1}{2} c_1 \delta$ on an open neighborhood $U$ of $\mathcal{C}$, while on the compact set $\overline{\Omega} \setminus U$ we have $\rho(x) \le -\eta < 0$. Shifting the center to $x_0^* + \tau v$ ($\tau > 0$) gives defining function
$$
\rho_\tau(x) := (x - x_0^* - \tau v)^T M (x - x_0^* - \tau v) - (s^*)^2 = \rho(x) - 2\tau v^T M(x - x_0^*) + \tau^2 v^T M v.
$$
For sufficiently small $\tau > 0$, $\rho_\tau(x) \le -\frac{1}{2} c_1 \delta \tau + C\tau^2 < 0$ on $\overline{\Omega} \cap U$ and $\rho_\tau(x) \le -\eta + O(\tau) < 0$ on $\overline{\Omega} \setminus U$. Thus $\overline{\Omega}$ lies strictly inside $(x_0^* + \tau v) + s^* E$, allowing $s^*$ to be strictly decreased, contradicting minimality. Hence $0 \in K$. By Carathéodory's theorem in $\mathbb{R}^3$, $0$ is a convex combination of at most $4$ (and at least $2$, since $|n(Q)| = 1$) points $n(Q^{(k)})$ with $Q^{(k)} \in \mathcal{C}$. $\square$

### Lemma 2.2 (Exact Fixed-Sign Gradient Kernel Identity and Sharpness)
For every $z \in \mathbb{R}^3 \setminus \{0\}$, every $n \in \mathbb{R}^3$, and every $t \in \mathbb{R}$,
$$
n \cdot \nabla K_W(z) - n_3 \partial_{z_3} K_N(z) = \frac{\big(3 z_3^2 + (2t - 1)|z|^2\big)(z \cdot n)}{8\pi |z|^5}.
$$
Moreover:
1. On the open half-space $\{z \in \mathbb{R}^3 : z \cdot n > 0\}$, the right-hand side is strictly positive a.e. if $t \ge \tfrac{1}{2}$, strictly negative a.e. if $t \le -1$, and takes both strictly positive and strictly negative values on nonempty open subsets whenever $-1 < t < \tfrac{1}{2}$ (for every $n \ne 0$).
2. Among all constant-coefficient linear combinations $(A n) \cdot \nabla K_W(z) + (w \cdot n)\partial_{z_3} K_N(z)$ ($A \in \mathbb{R}^{3\times 3}$, $w \in \mathbb{R}^3$), a fixed sign on $\{z \cdot n > 0\}$ for all $n \in S^2$ requires $A = c I$ and $w = -c e_3$, so $(-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$ is the sharp range of this boundary-gradient method.

*Proof.* Direct differentiation of $K_N(z) = (4\pi|z|)^{-1}$ and $K_P(z) = (8\pi)^{-1}(|z|^{-1} - z_3^2 |z|^{-3})$ gives
$$
\nabla K_N(z) = -\frac{z}{4\pi |z|^3}, \qquad \nabla K_P(z) = \frac{(3 z_3^2 - |z|^2) z - 2 z_3 |z|^2 e_3}{8\pi |z|^5}.
$$
Therefore,
$$
\nabla K_W(z) = \nabla K_P(z) - t \nabla K_N(z) = \frac{\big(3 z_3^2 + (2t - 1)|z|^2\big) z - 2 z_3 |z|^2 e_3}{8\pi |z|^5}.
$$
Taking the dot product with $n$ and subtracting $n_3 \partial_{z_3} K_N(z) = -\frac{2 n_3 z_3 |z|^2}{8\pi |z|^5}$ cancels the $e_3$ term identically and yields the displayed identity.

Write $s := z_3 / |z| \in [-1, 1]$; then $3 z_3^2 + (2t - 1)|z|^2 = |z|^2 (3 s^2 + 2t - 1)$. As $s$ varies over $[-1, 1]$, $3 s^2 + 2t - 1$ ranges over $[2t - 1, 2t + 2]$, vanishing only on the plane $z_3 = 0$ (at $t = \tfrac{1}{2}$) or the line $z_1 = z_2 = 0$ (at $t = -1$), both of Lebesgue measure zero. For every $n \ne 0$, the image of $z \mapsto z_3^2/|z|^2$ on $\{z \cdot n > 0\}$ is $(0, 1]$ (if $n = \pm e_3$), $[0, 1)$ (if $n_3 = 0$), or $[0, 1]$ (otherwise), so its closure is always $[0, 1]$; thus $3 s^2 + 2t - 1$ changes sign on $\{z \cdot n > 0\}$ if and only if $-1 < t < \tfrac{1}{2}$. For sharpness (2), $(A n)\cdot \nabla K_W + (w\cdot n)\partial_3 K_N = \frac{(3 z_3^2 + (2t-1)|z|^2)(z \cdot A n) - 2 z_3 |z|^2 ((A^T e_3 + w)\cdot n)}{8\pi |z|^5}$. For a fixed $n$ with $n_3 = 0$, letting $z$ approach $z_3 = 0$ shows $z \cdot (A n)$ cannot change sign on $\{z \cdot n > 0, z_3 = 0\}$ unless $A n \parallel n$; testing all $n \in S^2$ forces $A = c I$, and then letting $z \cdot n \to 0^+$ while $z_3 \ne 0$ forces $(A^T e_3 + w)\cdot n = 0$ for all $n$, i.e., $w = -c e_3$. $\square$

### Proof of Theorem 1
Rotate coordinates so $e = e_3$. Let $E^*$ be the minimal enclosing homothetic copy of $E$ containing $\overline{\Omega}$ from Lemma 2.1, with balanced contact points $Q^{(1)}, \dots, Q^{(m)} \in \partial E^* \cap \partial\Omega$ ($2 \le m \le 4$) and weights $\theta_k > 0$ satisfying $\sum_{k=1}^m \theta_k n(Q^{(k)}) = 0$.

Since $E^*$ is a translate and positive dilation of $E$, the scale-invariance of the homogeneous degree-$0$ Fourier multipliers for $\nabla u$ implies $\nabla u_{E^*}|_{E^*} = \nabla u_E|_E = \nabla u_\Omega|_\Omega$. By Lemma 1.1, both $D^2 W_{E^*}|_{E^*} = D^2 W_\Omega|_\Omega$ and $\nabla(\partial_3 N_{E^*})|_{E^*} = \nabla(\partial_3 N_\Omega)|_\Omega$. Setting $D := E^* \setminus \overline{\Omega}$, since $\Omega$ is a Lipschitz domain we have $|\partial\Omega| = 0$ and $\chi_{E^*} - \chi_\Omega = \chi_D$ a.e. on $\mathbb{R}^3$. Hence $W_D = W_{E^*} - W_\Omega$ and $N_D = N_{E^*} - N_\Omega$ satisfy
$$
D^2 W_D \equiv 0 \quad\text{and}\quad \nabla(\partial_3 N_D) \equiv 0 \qquad \text{on } \Omega.
$$
Because $\Omega$ is open and connected, there exist a constant vector $v_0 \in \mathbb{R}^3$ and a constant scalar $\sigma_0 \in \mathbb{R}$ such that
$$
\nabla W_D(x) \equiv v_0 \quad\text{and}\quad \partial_3 N_D(x) \equiv \sigma_0 \qquad \forall\, x \in \Omega.
$$
By Lemma 1.2(2), $\nabla W_D$ and $\partial_3 N_D$ are continuous on all of $\mathbb{R}^3$, so $\nabla W_D(Q^{(k)}) = v_0$ and $\partial_3 N_D(Q^{(k)}) = \sigma_0$ at every contact point $Q^{(k)} \in \partial\Omega \subset \overline{\Omega}$, AND are given by the absolutely convergent integrals of $\nabla K_W$ and $\partial_3 K_N$ over $D$. Taking the $\theta_k$-weighted sum and applying Lemma 2.2 gives
$$
\begin{aligned}
0 &= \left(\sum_{k=1}^m \theta_k n(Q^{(k)})\right)\!\cdot v_0 - \left(\sum_{k=1}^m \theta_k n_3(Q^{(k)})\right)\sigma_0 \\
  &= \sum_{k=1}^m \theta_k \Big(n(Q^{(k)})\cdot \nabla W_D(Q^{(k)}) - n_3(Q^{(k)})\partial_3 N_D(Q^{(k)})\Big) \\
  &= \sum_{k=1}^m \frac{\theta_k}{8\pi} \int_D \frac{\big(3(Q_3^{(k)} - y_3)^2 + (2t - 1)|Q^{(k)} - y|^2\big)\big((Q^{(k)} - y)\cdot n(Q^{(k)})\big)}{|Q^{(k)} - y|^5}\,dy.
\end{aligned}
$$
Because $E^*$ is strictly convex and $D \subset E^*$, every $y \in D$ satisfies $(Q^{(k)} - y)\cdot n(Q^{(k)}) > 0$. By Lemma 2.2(1), for $t \ge \tfrac{1}{2}$ every integrand is strictly positive a.e. on $D$ (and for $t \le -1$ strictly negative a.e. on $D$). Since every $\theta_k > 0$, this forces $|D| = 0$. Because $D = E^* \setminus \overline{\Omega}$ is open, $D = \emptyset$, so $E^* \subset \overline{\Omega}$. Since $\Omega \subset E^*$ and every Lipschitz domain coincides with the interior of its closure, $\Omega = \operatorname{int}(\overline{\Omega}) \supset E^* \supset \Omega$, whence $\Omega = E^*$. $\square$

---

## 3. Theorem 2: Exact Ellipsoidal Exterior Positivity, Virial Identity, and Variational Obstacle Rigidity for All $t \notin (0, 1)$

To reach the regime $t \in (-1, 0]$ missed by Theorem 1—and to remove the requirement of matching $\nabla(\partial_3 N_\Omega)$—we establish an exact global exterior positivity property for $P_E^{(e)}$ and $W_E$ outside *every* ellipsoid in $\mathbb{R}^3$.

### Theorem 2A (Exact Global Exterior Positivity for Arbitrary Triaxial and Tilted Ellipsoids)
Let $E \subset \mathbb{R}^3$ be any nondegenerate ellipsoid, written in its principal-axis coordinates as $E = \{x \in \mathbb{R}^3 : \sum_{i=1}^3 x_i^2 / a_i^2 < 1\}$ with semi-axes $a_1, a_2, a_3 > 0$, and let $e = (e_1, e_2, e_3)^T \in S^2$ be an arbitrary unit vector (not necessarily aligned with any principal axis of $E$). Let $Q_{N,E}, Q_{P^{(e)},E}, Q_{W,E}$ denote the unique quadratic polynomials on $\mathbb{R}^3$ coinciding with $N_E, P_E^{(e)}, W_E = P_E^{(e)} - t N_E$ inside $E$, and for $x \in \mathbb{R}^3 \setminus \overline{E}$ let $\lambda(x) > 0$ be the unique positive root of $S(\lambda) := \sum_{i=1}^3 \frac{x_i^2}{a_i^2 + \lambda} = 1$. Set $\Delta(s) := \sqrt{(a_1^2 + s)(a_2^2 + s)(a_3^2 + s)}$. Then for every $x \in \mathbb{R}^3 \setminus \overline{E}$:
1. **Exact positive representation of $P_E^{(e)} - Q_{P^{(e)},E}$:**
   $$
   P_E^{(e)}(x) - Q_{P^{(e)}, E}(x) = \frac{a_1 a_2 a_3}{8} \int_0^{\lambda(x)} \left[\left(\sum_{k=1}^3 \frac{e_k^2}{a_k^2 + s}\right)\!\left(\sum_{i=1}^3 \frac{x_i^2}{a_i^2 + s} - 1\right) + 2\left(\sum_{k=1}^3 \frac{e_k x_k}{a_k^2 + s}\right)^2\right]\frac{s}{\Delta(s)}\,ds > 0.
   $$
2. **Exact orthogonal decomposition and positivity of $N_E - P_E^{(e)}$:** Choosing any orthonormal basis $\{e^{(1)}, e^{(2)}, e\}$ of $\mathbb{R}^3$, we have globally on $\mathbb{R}^3$
   $$
   N_E(x) - P_E^{(e)}(x) = P_E^{(e^{(1)})}(x) + P_E^{(e^{(2)})}(x),
   $$
   and hence $(N_E - P_E^{(e)})(x) - Q_{N - P^{(e)}, E}(x) > 0$ for every $x \in \mathbb{R}^3 \setminus \overline{E}$.
3. **Global exterior obstacle sign for $W_E$:** For every $x \in \mathbb{R}^3 \setminus \overline{E}$,
   $$
   W_E(x) > Q_{W,E}(x) \quad \forall\, t \le 0, \qquad W_E(x) < Q_{W,E}(x) \quad \forall\, t \ge 1.
   $$

*Proof.* By the classical Ferrers–Dyson formulas for an ellipsoid $E$, for all $x \in \mathbb{R}^3$ (setting $\lambda(x) = 0$ for $x \in \overline{E}$):
$$
N_E(x) = \frac{a_1 a_2 a_3}{4} \int_{\lambda(x)}^\infty \big(1 - S(s)\big)\,\frac{ds}{\Delta(s)},
$$
and for each $k \in \{1, 2, 3\}$, the Newtonian potential of the linear density $y_k \chi_E(y)$ is
$$
N_E^{(k)}(x) := \frac{1}{4\pi}\int_E \frac{y_k}{|x-y|}\,dy = \frac{a_1 a_2 a_3 a_k^2}{4}\, x_k \int_{\lambda(x)}^\infty \frac{1 - S(s)}{(a_k^2 + s)\Delta(s)}\,ds.
$$
(Verification: inside $E$, $\lambda \equiv 0$, $\Delta_x[x_k \int_0^\infty (1 - S(s))/((a_k^2+s)\Delta(s))\,ds] = 4 x_k \int_0^\infty \frac{d}{ds}[((a_k^2+s)\Delta(s))^{-1}]\,ds = -\frac{4 x_k}{a_1 a_2 a_3 a_k^2}$, so $-\Delta N_E^{(k)} = x_k \chi_E$; outside $E$, the same integrand vanishes at $s = \lambda(x)$, so no boundary terms appear under first differentiation, $N_E^{(k)} \in C^1(\mathbb{R}^3)$, $\Delta N_E^{(k)} = 0$ on $\mathbb{R}^3 \setminus \overline{E}$, and $N_E^{(k)}(x) = O(|x|^{-2})$ at infinity.)

Let $N_E^{(e)} := \sum_{k=1}^3 e_k N_E^{(k)}$. By Lemma 1.2(1) in rotated coordinates along $e$,
$$
2 P_E^{(e)}(x) = N_E(x) + (e\cdot x)(e\cdot \nabla N_E(x)) - (e\cdot \nabla) N_E^{(e)}(x).
$$
Since $1 - S(\lambda(x)) = 0$ for $x \notin \overline{E}$, differentiating under the integral sign produces zero lower-limit boundary terms, giving for every $x \in \mathbb{R}^3$:
$$
e \cdot \nabla N_E(x) = -\frac{a_1 a_2 a_3}{2}\int_{\lambda(x)}^\infty X_s\,\frac{ds}{\Delta(s)}, \qquad X_s := \sum_{k=1}^3 \frac{e_k x_k}{a_k^2 + s},
$$
$$
(e \cdot \nabla) N_E^{(e)}(x) = \frac{a_1 a_2 a_3}{4}\int_{\lambda(x)}^\infty \left[\left(\sum_{k=1}^3 \frac{e_k^2 a_k^2}{a_k^2 + s}\right)(1 - S(s)) - 2\left(\sum_{k=1}^3 \frac{e_k a_k^2 x_k}{a_k^2 + s}\right) X_s\right]\frac{ds}{\Delta(s)}.
$$
Substituting these into $2 P_E^{(e)}(x)$ and using $\sum_{k=1}^3 e_k^2 = 1$ so that $1 - \sum_k \frac{e_k^2 a_k^2}{a_k^2 + s} = s \sum_k \frac{e_k^2}{a_k^2 + s} =: s E_s$ and $e \cdot x - \sum_k \frac{e_k a_k^2 x_k}{a_k^2 + s} = s X_s$, we obtain the exact global formula
$$
P_E^{(e)}(x) = \frac{a_1 a_2 a_3}{8} \int_{\lambda(x)}^\infty \Big[E_s \big(1 - S(s)\big) - 2 X_s^2\Big]\frac{s}{\Delta(s)}\,ds \qquad \forall\, x \in \mathbb{R}^3.
$$
Because $Q_{P^{(e)}, E}(x)$ is given by the identical integral over $s \in (0, \infty)$, subtracting yields
$$
P_E^{(e)}(x) - Q_{P^{(e)}, E}(x) = -\frac{a_1 a_2 a_3}{8}\int_0^{\lambda(x)} \Big[E_s\big(1 - S(s)\big) - 2 X_s^2\Big]\frac{s}{\Delta(s)}\,ds = \frac{a_1 a_2 a_3}{8}\int_0^{\lambda(x)} \Big[E_s\big(S(s) - 1\big) + 2 X_s^2\Big]\frac{s}{\Delta(s)}\,ds.
$$
For $x \notin \overline{E}$, $\lambda(x) > 0$, and for every $s \in (0, \lambda(x))$ we have $S(s) > S(\lambda(x)) = 1$, $E_s > 0$, $2 X_s^2 \ge 0$, and $s/\Delta(s) > 0$; thus $P_E^{(e)}(x) - Q_{P^{(e)}, E}(x) > 0$ strictly.

For (2), in Fourier space $\widehat{P_E^{(e)}}(\xi) = \frac{(e\cdot\xi)^2}{|\xi|^4}\widehat{\chi_E}(\xi)$. For any orthonormal basis $\{e^{(1)}, e^{(2)}, e\}$, $(e^{(1)}\cdot\xi)^2 + (e^{(2)}\cdot\xi)^2 + (e\cdot\xi)^2 = |\xi|^2$, hence $\widehat{N_E - P_E^{(e)}} = \widehat{P_E^{(e^{(1)})}} + \widehat{P_E^{(e^{(2)})}}$, giving $N_E - P_E^{(e)} = P_E^{(e^{(1)})} + P_E^{(e^{(2)})}$ globally on $\mathbb{R}^3$ and strict exterior positivity by (1). Finally, since $N_E(x) - Q_{N,E}(x) = \frac{a_1 a_2 a_3}{4}\int_0^{\lambda(x)}(S(s)-1)\frac{ds}{\Delta(s)} > 0$, writing $W_E - Q_{W,E} = (P_E^{(e)} - Q_{P^{(e)},E}) + (-t)(N_E - Q_{N,E})$ for $t \le 0$ and $-(W_E - Q_{W,E}) = [(N_E - P_E^{(e)}) - Q_{N-P^{(e)},E}] + (t - 1)(N_E - Q_{N,E})$ for $t \ge 1$ proves (3). $\square$

### Lemma 3.1 (Distributional Virial Identity for Arbitrary Bounded Measurable Sets)
Let $\Omega \subset \mathbb{R}^3$ be any bounded measurable set such that $W_\Omega(x) = \frac{1}{2}(x - x_0)^T H (x - x_0) + c_\Omega$ a.e. on $\Omega$ for some $x_0 \in \mathbb{R}^3$, symmetric $H \in \mathbb{R}^{3\times 3}$, and $c_\Omega \in \mathbb{R}$. Then
$$
\int_\Omega W_\Omega(x)\,dx = \frac{4}{5} c_\Omega |\Omega|, \qquad \int_\Omega \frac{1}{2}(x - x_0)^T H (x - x_0)\,dx = -\frac{1}{5} c_\Omega |\Omega|.
$$

*Proof.* Translate coordinates so $x_0 = 0$. Define $I(s) := \int_{s\Omega}\int_{s\Omega} K_W(x - y)\,dy\,dx = \int_{s\Omega} W_{s\Omega}(x)\,dx$ for $s > 0$. Since $K_W(s z) = s^{-1} K_W(z)$, changing variables $x = s\tilde{x}$, $y = s\tilde{y}$ gives $I(s) = s^5 I(1)$, so $I'(1) = 5 \int_\Omega W_\Omega\,dx$. On the other hand, by symmetry $K_W(-z) = K_W(z)$,
$$
I(s) - I(1) = \int_{\mathbb{R}^3} (\chi_{s\Omega} - \chi_\Omega)(W_{s\Omega} + W_\Omega)\,dx = \int_\Omega \Big[\big(s^5 W_\Omega(y) - s^2 W_\Omega(y/s)\big) + \big(s^3 W_\Omega(s y) - W_\Omega(y)\big)\Big]\,dy,
$$
where we substituted $x = s y$ in the integrals over $s\Omega$ and used $W_{s\Omega}(x) = s^2 W_\Omega(x/s)$. Since $W_\Omega \in C^1(\mathbb{R}^3)$ (Lemma 1.2(2)), the mean value theorem bounds the difference quotient uniformly on $\Omega$ for $s \in [\tfrac{1}{2}, 2]$, and dominated convergence gives
$$
5 \int_\Omega W_\Omega\,dy = I'(1) = 2 \int_\Omega \big(3 W_\Omega(y) + y \cdot \nabla W_\Omega(y)\big)\,dy.
$$
Inside $\Omega$, $y \cdot \nabla W_\Omega(y) = y^T H y = 2(W_\Omega(y) - c_\Omega)$, so $5\int_\Omega W_\Omega = 10\int_\Omega W_\Omega - 4 c_\Omega |\Omega|$, yielding $\int_\Omega W_\Omega = \frac{4}{5} c_\Omega |\Omega|$ and $\int_\Omega \frac{1}{2} y^T H y = \int_\Omega (W_\Omega - c_\Omega) = -\frac{1}{5} c_\Omega |\Omega|$. $\square$

### Theorem 2B (Global Variational Obstacle Uniqueness & Energy Comparison for ALL $t \notin (0, 1)$)
Fix any $t \in (-\infty, 0] \cup [1, +\infty)$, and define the definite-sign quadratic energy
$$
\mathcal{I}_t(\rho) := \int_{\mathbb{R}^3} \rho(x) (K_W * \rho)(x)\,dx = (2\pi)^{-3}\int_{\mathbb{R}^3} |\widehat{\rho}(\xi)|^2 m_t(\xi)\,d\xi, \qquad \rho \in L^1(\mathbb{R}^3) \cap L^2(\mathbb{R}^3).
$$
Let $\Omega \subset \mathbb{R}^3$ be a bounded, connected Lipschitz domain with uniform interior strain, so $W_\Omega(x) = Q(x) = \frac{1}{2}(x - x_0)^T H(x - x_0) + c_\Omega$ on $\Omega$ (noting $H$ is strictly negative definite for $t \le 0$ and strictly positive definite for $t \ge 1$, so the center $x_0$ is unique). Suppose $D^2 W_\Omega = H = D^2 W_E$ matches the $W$-Hessian of some ellipsoid $E$ (with **no** matching of $\nabla(\partial_3 N_\Omega)$ or Eshelby rotation required), and let $E_{s_*} = x_0 + s_* E$ be the unique homothetic copy of $E$ centered at $x_0$ with $|E_{s_*}| = |\Omega|$ and central potential value $c_{E_{s_*}} = W_{E_{s_*}}(x_0)$. Then:
1. **Unconditional energy-comparison identity:** Writing $\phi_{E_{s_*}}(x) := W_{E_{s_*}}(x) - Q_{E_{s_*}}(x)$,
   $$
   \mathcal{I}_t(\chi_\Omega - \chi_{E_{s_*}}) = \frac{6}{5}(c_\Omega - c_{E_{s_*}})|\Omega| - 2 \int_\Omega \phi_{E_{s_*}}(x)\,dx.
   $$
   In particular, for $t \le 0$ we always have $c_\Omega \ge c_{E_{s_*}}$ (and for $t \ge 1$, $c_\Omega \le c_{E_{s_*}}$), with **equality if and only if $\Omega = E_{s_*}$**.
2. **Global variational obstacle rigidity:** If $W_\Omega(x) \ge Q(x)$ everywhere on $\mathbb{R}^3$ (for $t \le 0$) or $W_\Omega(x) \le Q(x)$ everywhere on $\mathbb{R}^3$ (for $t \ge 1$), then $\Omega = E_{s_*}$ is an ellipsoid.
3. **Nonlocal obstacle minimization:** For $t < 0$ (resp. $t > 1$), the operator $\mathcal{L}_t := \mathcal{F}^{-1} m_t(\xi)^{-1} \mathcal{F}$ (resp. $-\mathcal{L}_t$) defines a strictly convex coercive quadratic energy $\mathcal{E}_t(u) = \frac{1}{2}\langle u, \pm\mathcal{L}_t u \rangle \asymp \|\nabla u\|_{L^2(\mathbb{R}^3)}^2$ on $\dot{H}^1(\mathbb{R}^3)$, and $W_E$ (resp. $-W_E$) is the unique minimizer of $\mathcal{E}_t$ over $\{u \in \dot{H}^1(\mathbb{R}^3) : u \ge \pm Q_{W,E}\}$.

*Proof.* First note that for any nonzero $v \in \mathbb{R}^3$,
$$
v^T H v\, |\Omega| = \int_\Omega (v\cdot\nabla)^2 W_\Omega\,dx = -(2\pi)^{-3}\int_{\mathbb{R}^3} (v\cdot\xi)^2 m_t(\xi)|\widehat{\chi_\Omega}(\xi)|^2\,d\xi,
$$
which is strictly negative for $t \le 0$ and strictly positive for $t \ge 1$ (since $m_t(\xi)$ has strict fixed sign a.e. even at $t = 0$ and $t = 1$, and $\widehat{\chi_\Omega}$ is real-analytic and nonzero). Thus $H$ is invertible and $x_0$ is unique.

Let $q(x) := \frac{1}{2}(x - x_0)^T H (x - x_0)$ and let $E_{s_*} = x_0 + s_* E$ have $|E_{s_*}| = |\Omega|$. On $E_{s_*}$, $W_{E_{s_*}} = Q_{E_{s_*}} = q + c_{E_{s_*}}$; everywhere on $\mathbb{R}^3$, $W_{E_{s_*}} = q + c_{E_{s_*}} + \phi_{E_{s_*}}$, where by Theorem 2A(3), $\phi_{E_{s_*}} \ge 0$ for $t \le 0$ and $\phi_{E_{s_*}} \le 0$ for $t \ge 1$ (strictly outside $\overline{E_{s_*}}$). By self-adjointness $\int_{E_{s_*}} W_\Omega = \int_\Omega W_{E_{s_*}}$ and Lemma 3.1 applied to both $\Omega$ and $E_{s_*}$:
$$
\begin{aligned}
\mathcal{I}_t(\chi_\Omega - \chi_{E_{s_*}}) &= \int_\Omega W_\Omega\,dx - 2 \int_\Omega W_{E_{s_*}}\,dx + \int_{E_{s_*}} W_{E_{s_*}}\,dx \\
&= \frac{4}{5} c_\Omega |\Omega| - 2\left(\int_\Omega q\,dx + c_{E_{s_*}}|\Omega| + \int_\Omega \phi_{E_{s_*}}\,dx\right) + \frac{4}{5} c_{E_{s_*}} |\Omega| \\
&= \frac{4}{5} c_\Omega |\Omega| - 2\left(-\frac{1}{5} c_\Omega |\Omega| + c_{E_{s_*}}|\Omega| + \int_\Omega \phi_{E_{s_*}}\,dx\right) + \frac{4}{5} c_{E_{s_*}} |\Omega| \\
&= \frac{6}{5}(c_\Omega - c_{E_{s_*}})|\Omega| - 2\int_\Omega \phi_{E_{s_*}}\,dx.
\end{aligned}
$$
For $t \le 0$, $\mathcal{I}_t(\chi_\Omega - \chi_{E_{s_*}}) \ge 0$ and $2\int_\Omega \phi_{E_{s_*}} \ge 0$, so $c_\Omega - c_{E_{s_*}} \ge 0$; if $c_\Omega \le c_{E_{s_*}}$, then $\mathcal{I}_t(\chi_\Omega - \chi_{E_{s_*}}) = 0$, forcing $\widehat{\chi_\Omega} = \widehat{\chi_{E_{s_*}}}$ a.e. (as $m_t > 0$ a.e.), hence $\chi_\Omega = \chi_{E_{s_*}}$ a.e. and $\Omega = E_{s_*}$ (Lipschitz domains are interiors of their closures). The case $t \ge 1$ is identical with reversed signs.

For (2), take $t \le 0$ (the case $t \ge 1$ reverses all inequalities) and set $\delta := c_{E_{s_*}} - c_\Omega$. On $\Omega$, $W_\Omega - W_{E_{s_*}} = Q - W_{E_{s_*}} \le Q - Q_{E_{s_*}} = -\delta$ by Theorem 2A(3). On $E_{s_*}$, $W_{E_{s_*}} - W_\Omega = Q_{E_{s_*}} - W_\Omega \le Q_{E_{s_*}} - Q = +\delta$ by hypothesis. Hence
$$
0 \le \mathcal{I}_t(\chi_\Omega - \chi_{E_{s_*}}) = \int_\Omega (W_\Omega - W_{E_{s_*}})\,dx + \int_{E_{s_*}} (W_{E_{s_*}} - W_\Omega)\,dx \le -\delta |\Omega| + \delta |E_{s_*}| = 0,
$$
forcing $\chi_\Omega = \chi_{E_{s_*}}$ a.e. and $\Omega = E_{s_*}$.

For (3), for $t < 0$, $\tau := -t > 0$ gives $\frac{1}{1+\tau}|\xi|^2 \le m_t(\xi)^{-1} = \frac{|\xi|^4}{\xi_3^2 + \tau |\xi|^2} \le \frac{1}{\tau}|\xi|^2$, so $\mathcal{E}_t$ is strictly convex and equivalent to $\frac{1}{2}\|\nabla u\|_{L^2}^2$ on $\dot{H}^1(\mathbb{R}^3)$. For any $u \in \dot{H}^1(\mathbb{R}^3)$ with $u \ge Q_{W,E}$, writing $v = u - W_E$ gives $\mathcal{E}_t(u) - \mathcal{E}_t(W_E) = \mathcal{E}_t(v) + \langle \mathcal{L}_t W_E, v \rangle = \mathcal{E}_t(v) + \int_E (u - Q_{W,E})\,dx \ge \mathcal{E}_t(v) \ge 0$, with equality iff $v = 0$. The case $t > 1$ is identical for $-\mathcal{L}_t$ and $-W_E$. $\square$

---

## 4. Theorem 3: Shifted-Axis Rotational Identity, Observable Field-Symmetry Rigidity, and Toroidal Obstructions

### Theorem 3A (Exact Shifted-Axis Rotational Energy Identity & Universal Global Inequality)
Let $\Omega \subset \mathbb{R}^3$ be any bounded, connected Lipschitz domain with uniform interior strain, translated so its volume centroid lies at the origin ($\int_\Omega x\,dx = 0$). Let $M_{ij} := \int_\Omega x_i x_j\,dx$ be its centered second-moment matrix, and write $W_\Omega(x) = Q(x) = \frac{1}{2} x^T H x + b \cdot x + c$ on $\Omega$, with horizontal block $H_\perp := \begin{pmatrix} H_{11} & H_{12} \\ H_{12} & H_{22} \end{pmatrix}$ and $b_\perp := (b_1, b_2)^T$. Define the moment-Hessian pairing
$$
\mathcal{Q}(H, M) := (H_{11} - H_{22})(M_{11} - M_{22}) + 4 H_{12} M_{12} + H_{13} M_{13} + H_{23} M_{23},
$$
and for any vertical axis shift $p = (p_1, p_2)^T \in \mathbb{R}^2$, let $L_p := (x_1 - p_1)\partial_2 - (x_2 - p_2)\partial_1$ and $J := \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$. Then:
1. **Exact global rotational identity (all $t \in \mathbb{R}$ and all $p \in \mathbb{R}^2$):**
   $$
   (2\pi)^{-3} \int_{\mathbb{R}^3} |\widehat{L_p \chi_\Omega}(\xi)|^2 m_t(\xi)\,d\xi = \mathcal{Q}(H, M) - |\Omega|\,\Big(p \cdot b_\perp + (J p)^T H_\perp (J p)\Big).
   $$
2. **Universal global inequality (no symmetry assumption on $\Omega$):**
   - If $t \le 0$ (where $-H_\perp > 0$ and $\det H_\perp > 0$),
     $$
     \mathcal{Q}(H, M) \ge \frac{|\Omega|}{4 \det H_\perp}\, b_\perp^T (-H_\perp) b_\perp \ge 0.
     $$
   - If $t \ge 1$ (where $H_\perp > 0$ and $\det H_\perp > 0$),
     $$
     \mathcal{Q}(H, M) \le -\frac{|\Omega|}{4 \det H_\perp}\, b_\perp^T H_\perp b_\perp \le 0.
     $$
   In both regimes, if $b_\perp \ne 0$, the first inequality is **strict**; equality holds if and only if $b_\perp = 0$ and $\Omega$ is globally invariant under all rotations about the centroid axis $\{x_1 = x_2 = 0\}$.

*Proof.* Since $L_p$ generates rotations about the vertical line $\{(p_1, p_2, s) : s \in \mathbb{R}\}$, $L_p$ is divergence-free ($L_p^* = -L_p$) and commutes with the axially symmetric Fourier multiplier $m_t(\xi)$. Moreover, $f_p := L_p \chi_\Omega = \operatorname{div}(\chi_\Omega(-(x_2-p_2), x_1-p_1, 0))$ is a compactly supported finite Radon measure (the boundary surface measure weighted by the normal component of $(-(x_2-p_2), x_1-p_1, 0)$) with $|\widehat{f_p}(\xi)|/|\xi| \in L^2(\mathbb{R}^3)$. Convolving $\chi_\Omega$ with radial mollifiers (exactly as in `#2021` `rotation.md`) justifies both $L_p W_\Omega = K_W * f_p$ and the Plancherel/integration-by-parts identity
$$
(2\pi)^{-3}\int_{\mathbb{R}^3} |\widehat{f_p}(\xi)|^2 m_t(\xi)\,d\xi = \langle f_p, L_p W_\Omega \rangle = \langle L_p \chi_\Omega, L_p Q \rangle = -\int_\Omega L_p^2 Q(x)\,dx.
$$
Expanding $-L_p^2 Q(x)$ term by term:
- $-L_0^2\big(\frac{1}{2} H_{11} x_1^2 + \frac{1}{2} H_{22} x_2^2 + H_{12} x_1 x_2 + H_{13} x_1 x_3 + H_{23} x_2 x_3\big) = (H_{11}-H_{22})(x_1^2 - x_2^2) + 4 H_{12} x_1 x_2 + H_{13} x_1 x_3 + H_{23} x_2 x_3$;
- all degree-$1$ terms integrate to $0$ because $\int_\Omega x\,dx = 0$;
- the constant (degree-$0$ in $x$) terms of $-L_p^2 Q$ equal $-p_1 b_1 - p_2 b_2 - p_1^2 H_{22} + 2 p_1 p_2 H_{12} - p_2^2 H_{11} = -p \cdot b_\perp - (J p)^T H_\perp (J p)$.

Integrating over $\Omega$ proves (1). For (2), let $t \le 0$ so $m_t(\xi) > 0$ a.e. and $-H_\perp > 0$. The right-hand side of (1) is a strictly convex quadratic in $p \in \mathbb{R}^2$ bounded below by $0$. Its unique minimizer is $p^* = -\frac{1}{2}(J^T H_\perp J)^{-1} b_\perp = -\frac{1}{2\det H_\perp} H_\perp b_\perp$ (since $J^T H_\perp^{-1} J = (\det H_\perp)^{-1} H_\perp$ for every invertible $2 \times 2$ symmetric matrix $H_\perp$). Evaluating at $p = p^*$ yields
$$
0 \le \mathcal{I}_t(L_{p^*} \chi_\Omega) = \mathcal{Q}(H, M) + \frac{|\Omega|}{4\det H_\perp} b_\perp^T H_\perp b_\perp.
$$
Equality forces $L_{p^*} \chi_\Omega = 0$ in $\mathcal{D}'(\mathbb{R}^3)$, so $\Omega$ is invariant under all rotations about the vertical axis through $p^*$; hence the volume centroid of $\Omega$ must lie on that axis, forcing $p^* = 0$ and therefore $b_\perp = 0$. Consequently, if $b_\perp \ne 0$ then $L_{p^*} \chi_\Omega \ne 0$ and the inequality is strict. The case $t \ge 1$ follows by reversing signs. $\square$

### Corollary 3B (Observable Field-Symmetry Rigidity & Weakened Axis-Intersection Condition)
Fix $t \in (-\infty, 0] \cup [1, +\infty)$, and let $\Omega \subset \mathbb{R}^3$ be a bounded, connected Lipschitz domain with uniform interior strain. Suppose ANY ONE of the following holds:
- **(Observable interior field symmetry — zero geometric moment assumption):** The interior $W$-Hessian $H$ commutes with rotations about $e$ (equivalently, in coordinates with $e = e_3$, the four observable displacement-gradient relations $\partial_1 u_1 = \partial_2 u_2$ and $\partial_1 u_2 = \partial_3 u_1 = \partial_3 u_2 = 0$ hold in $\Omega$);
- **(Second-moment symmetry, as in `#2021`):** The centered second-moment matrix $M$ commutes with rotations about $e$;
- **(Generalized pairing sign):** $\mathcal{Q}(H, M) \le 0$ (when $t \le 0$) or $\mathcal{Q}(H, M) \ge 0$ (when $t \ge 1$).

Then $b_\perp = 0$ and $\Omega$ is globally invariant under all rotations about the centroid axis parallel to $e$. If, in addition, the **closure** $\overline{\Omega}$ meets that axis at even a single point, then $\Omega$ is an ellipsoid of revolution.

*Proof.* Under any of the three conditions, Theorem 3A(2) forces $b_\perp = 0$ and $L_0 \chi_\Omega = 0$, so $\Omega$ is axisymmetric about the centroid axis $\{r = 0\}$ ($r = \sqrt{x_1^2 + x_2^2}$). By Lemma 1.1 and axisymmetry, $\partial_3 N_\Omega = \alpha z + \gamma$ in $\Omega$ with $-1 < \alpha < 0$. Then $h(x) := N_\Omega(x) - \frac{1}{2}\alpha z^2 - \gamma z + \frac{1+\alpha}{4} r^2$ is axisymmetric, independent of $z$, and harmonic on $\Omega$. On every ball in $\Omega \setminus \{r = 0\}$, $h_{rr} + \frac{1}{r} h_r = 0$, so $h(r) = C_0 \ln r + C_1$ locally, and hence globally on the connected open set $\Omega$ by unique continuation for harmonic functions. If $\overline{\Omega} \cap \{r = 0\} \ne \emptyset$, take a sequence $x^{(k)} \in \Omega$ converging to a point on $\{r = 0\}$. Since $N_\Omega \in C^{1,\gamma}(\mathbb{R}^3)$ is bounded near $\{r = 0\}$, $C_0 \ln r(x^{(k)})$ must stay bounded as $r(x^{(k)}) \to 0^+$, forcing $C_0 = 0$. Thus $N_\Omega$ is quadratic on $\Omega$, and by the Lipschitz Dive–Nikliborc converse (Kang–Milton [2008, Theorem 3.3]; Yuan–Huang–Wang [2023, Theorem 3.4]), $\Omega$ is an ellipsoid of revolution. $\square$

### Theorem 3C (Toroidal Obstruction Structure, Non-Ellipsoidal $\nabla\partial_3 N$-Tori, and Exact Thin-Torus Exclusion)
Let $\Omega \subset \mathbb{R}^3$ be a bounded, connected Lipschitz axisymmetric domain about the $x_3$-axis with $\overline{\Omega} \cap \{r = 0\} = \emptyset$ (toroidal class).
1. **Strict positivity of the logarithmic singularity ($C_0 > 0$):** If $\nabla(\partial_3 N_\Omega) = \text{const}$ in $\Omega$ (with no restriction on $t \in \mathbb{R}$), then inside $\Omega$
   $$
   N_\Omega(r, z) = \frac{1}{2}\alpha z^2 + \gamma z - \frac{1+\alpha}{4} r^2 + C_0 \ln r + C_1, \qquad -1 < \alpha < 0,
   $$
   where **$C_0 = \frac{1+\alpha}{2} r_*^2 > 0$** strictly for a point $(r_*, -\gamma/\alpha) \in \overline{\Omega}$ attaining $\max_{\mathbb{R}^3} N_\Omega$.
2. **Non-ellipsoidal solutions to the single condition $\nabla(\partial_3 N_\Omega) = \text{const}$:** For every $\alpha \in (-1, 0)$ and every $C_0 > 0$, choosing $C_1$ so that $\psi(r, z) := \frac{1}{2}\alpha z^2 - \frac{1+\alpha}{4} r^2 + C_0 \ln r + C_1$ has strictly positive maximum $\psi(r_*, 0) > 0$ (at $r_* = \sqrt{2 C_0/(1+\alpha)} > 0$), the classical Newtonian obstacle problem
   $$
   N^*(x) := \inf\big\{w \text{ superharmonic on } \mathbb{R}^3 : w \ge 0,\; w \ge \psi \text{ on } \mathbb{R}^3\big\}
   $$
   produces a bounded, non-ellipsoidal axisymmetric toroidal coincidence set $\Omega(\alpha, C_0) := \{N^* = \psi\}$ compactly separated from $\{r = 0\}$ whose Newtonian potential satisfies $N_{\Omega(\alpha, C_0)} = \psi$ on $\Omega(\alpha, C_0)$, and hence $\nabla(\partial_3 N_{\Omega(\alpha, C_0)}) = (0, 0, \alpha)^T$ is constant throughout $\Omega(\alpha, C_0)$. Thus the first condition $\nabla(\partial_3 N) = \text{const}$ alone does *not* force ellipsoidality even in the axisymmetric class.
3. **Exact asymptotic exclusion of thin circular-section tori:** Consider a thin axisymmetric torus of major radius $R \gg 1$ and cross-section $\Sigma_R = \{(u, z) : \rho < 1 + R^{-1} \eta(\theta) + O(R^{-2})\}$ in shifted coordinates $r = R + u$, $u = \rho\cos\theta$, $z = \rho\sin\theta$, satisfying $\nabla(\partial_3 N_\Omega) = \text{const}$ to order $O(R^{-1})$ (so $\alpha = -\tfrac{1}{2} + O(R^{-1})$ and $C_0 = \frac{1}{4} R^2 + O(R)$). Then:
   - At leading order $O(1)$, $N_0 = -\frac{1}{4}(u^2 + z^2) + \text{const}$ and $P_0 = -\frac{1}{16} u^2 - \frac{3}{16} z^2 + \text{const}$, so $W_{rr} - \frac{1}{r} W_r = 0$ fails at $O(1)$ for every $t \ne \tfrac{1}{4}$.
   - At order $O(R^{-1})$, matching $N_1^{\mathrm{cub}} = \frac{1}{12} u^3$ uniquely determines the $3$-fold cross-sectional distortion $\eta(\theta) = c_1 \cos\theta + \frac{1}{8}\cos(3\theta)$, and Lemma 1.2(1) yields the exact cubic part
     $$
     P_1^{\mathrm{cub}}(u, z) = \frac{1}{64} u^3 + \frac{1}{64} u z^2, \qquad W_1^{\mathrm{cub}}(u, z)\big|_{t=1/4} = -\frac{1}{192} u^3 + \frac{1}{64} u z^2 \not\equiv 0.
     $$
     In particular, the $u z^2$ coefficient of $W_1^{\mathrm{cub}}$ equals $\frac{1}{64} \ne 0$ for *every* $t \in \mathbb{R}$, ruling out thin circular-section tori across all $t \in \mathbb{R}$.

*Proof.*
For (1), since $N_\Omega > 0$ is continuous on $\mathbb{R}^3$ and $N_\Omega(x) \to 0$ as $|x| \to \infty$, $N_\Omega$ attains its global maximum $M > 0$ on $\mathbb{R}^3$. Because $N_\Omega$ is harmonic on $\mathbb{R}^3 \setminus \overline{\Omega}$ and vanishes at infinity, the maximum principle forces the maximum $M$ to be attained at some point $x_* \in \overline{\Omega}$ (with $r_* \ge \min_{\overline{\Omega}} r > 0$). By $C^1(\mathbb{R}^3)$ regularity (Lemma 1.2(2)), $\nabla N_\Omega(x_*) = 0$; evaluating $\partial_z N_\Omega = \alpha z + \gamma$ and $\partial_r N_\Omega = -\frac{1+\alpha}{2} r + \frac{C_0}{r}$ at $(r_*, z_*)$ yields $z_* = -\gamma/\alpha$ and $C_0 = \frac{1+\alpha}{2} r_*^2 > 0$.

For (2), since $-1 < \alpha < 0$ and $C_0 > 0$, $\psi(r, z) \to -\infty$ both as $r \to 0^+$ and as $|x| \to \infty$, while $\psi$ is strictly positive on a nonempty bounded open toroidal region around $(r_*, 0)$. Taking a radial harmonic upper barrier $M_0/|x|$ outside a ball containing $\{\psi > 0\}$ shows $0 \le N^*(x) = O(|x|^{-1})$ at infinity, and the coincidence set $\Omega := \{N^* = \psi\}$ is compactly contained in $\{r > 0\}$. Because $\psi$ is real-analytic on $\{r > 0\}$ with $-\Delta \psi \equiv 1 > 0$, standard obstacle-problem regularity gives $N^* \in C^{1,1}(\mathbb{R}^3)$ and $-\Delta N^* = (-\Delta\psi)\chi_\Omega = \chi_\Omega$ in $\mathcal{D}'(\mathbb{R}^3)$, so $N^* = N_\Omega$ and $\partial_3 N_\Omega = \alpha z$ inside $\Omega$.

For (3), expand the exact axisymmetric ring kernels $dN = \frac{r'}{4\pi}\frac{4 K(m)}{\sqrt{A}}$ and $dP = \frac{r'}{8\pi}\big(\frac{4 K(m)}{\sqrt{A}} - \frac{(z-z')^2 4 E(m)}{\sqrt{A} d^2}\big)$ for $r = R + u$, $r' = R + u'$, $d = \sqrt{(u-u')^2 + (z-z')^2} \ll R$:
$$
K_N^{\mathrm{ring}} = \frac{1}{2\pi}\left[\ln\!\frac{8R}{d} + \frac{u' - u}{2R}\ln\!\frac{8R}{d} + \frac{u + u'}{2R}\right] + O(R^{-2}\ln R).
$$
For the unperturbed unit disk $D = \{u^2 + z^2 < 1\}$, solving $-\Delta N_0 = \chi_D$ and $-\Delta N_0^{(z)} = z\chi_D$ gives inside $D$: $N_0 = \text{const} - \frac{1}{4}(u^2 + z^2)$ and $N_0^{(z)} = \frac{1}{4} z - \frac{1}{8} z(u^2 + z^2)$, whence Lemma 1.2(1) yields $P_0 = \frac{1}{2}(N_0 + z\partial_z N_0 - \partial_z N_0^{(z)}) = \text{const} - \frac{1}{16} u^2 - \frac{3}{16} z^2$. On $\Omega$, $W = \frac{1}{2} a_W r^2 + \frac{1}{2} c_W z^2 + d_W$ satisfies $W_{rr} - \frac{1}{r} W_r = 0$; at $O(1)$ this requires $W_{0,uu} = P_{0,uu} - t N_{0,uu} = -\frac{1}{8} + \frac{1}{2} t = 0$, i.e. $t = \frac{1}{4}$.

At $O(R^{-1})$, for $N$ the disk integral produces $N_1^{\mathrm{disk,cub}} = \frac{1}{16} u(u^2 + z^2)$ (via $-\Delta I_A = u\chi_D \implies I_A = \frac{1}{4} u - \frac{1}{8} u(u^2+z^2)$ and $\frac{1}{2}(I_A - u I_B)^{\mathrm{cub}} = \frac{1}{16} u(u^2+z^2)$). Adding a boundary perturbation $R^{-1} c_3 \cos(3\theta)$ adds $\frac{c_3}{6}(u^3 - 3 u z^2)$ inside $D$; matching $N_1^{\mathrm{target,cub}} = \frac{1}{12} u^3 = \frac{1}{16} u(u^2+z^2) + \frac{1}{48}(u^3 - 3 u z^2)$ forces $c_3 = \frac{1}{8}$ uniquely. For $N^{(z)}$, solving $-\Delta J = u z \chi_D$ gives $J = \frac{1}{8} u z - \frac{1}{12} u z(u^2+z^2)$ inside $D$, while the boundary density $z' c_3 \cos(3\theta) = \frac{c_3}{2}(\sin 4\theta - \sin 2\theta)$ adds $\frac{c_3}{2}\big(\frac{1}{8} r^4 \sin 4\theta - \frac{1}{4} r^2 \sin 2\theta\big) = \frac{1}{16}\big(\frac{1}{2} u z(u^2 - z^2) - \frac{1}{2} u z\big)$. Combining $N_1^{(z)} = \frac{1}{2}(J - u N_0^{(z)}) + N_1^{(z),\mathrm{bdry}}$ and applying $P_1 = \frac{1}{2}(N_1 + z\partial_z N_1 - \partial_z N_1^{(z)})$ yields $P_1^{\mathrm{cub}} = \frac{1}{64} u^3 + \frac{1}{64} u z^2$, hence $W_1^{\mathrm{cub}}|_{t=1/4} = -\frac{1}{192} u^3 + \frac{1}{64} u z^2$. $\square$

---

## 5. Theorem 4 (Complementary to `#2398`): Elementary Legendre-Wronskian Spheroidal Obstruction and Physical-Sphere Resonance Criterion

In `#2398`, local stability near all aligned spheroids and generic ellipsoids was established using a tridiagonal resolvent argument. We record two independent, elementary analytic results that complement `#2398` by giving (a) an 8-line closed-form ODE proof of the second-order obstruction at every aligned spheroid, and (b) a $t$-independent necessary condition on the physical frequency sphere illuminating why unaligned ellipsoids have empty first-order kernel.

### Theorem 4A (Elementary Legendre-Wronskian Proof of Spheroidal 2nd-Order Obstruction)
For any aligned spheroid $E_c = \{x_1^2 + x_2^2 + x_3^2/c^2 < 1\}$ ($c > 0$, $\kappa := c^{-2} - 1 \in (-1, \infty)$) and every integer $L \ge 3$:
1. The unique degree-$L$ first-order resonant ratio is
   $$
   t_L(c) = \frac{\int_{-1}^1 (1 - s^2)^L \frac{s^2/c^2}{D(s)^2}\,ds}{\int_{-1}^1 (1 - s^2)^L \frac{1}{D(s)}\,ds} \in (0, 1), \qquad D(s) := 1 + \kappa s^2,
   $$
   and $L \mapsto t_L(c)$ is strictly decreasing for every $c > 0$ (so at any fixed $t$, at most one degree $L \ge 3$ resonates).
2. In the second-order expansion $h = \varepsilon H + g$ ($H = \operatorname{Re}(z_0(\omega_1 + i\omega_2)^L)$, $\|g\|_{H^{-1}} = O(\varepsilon^2)$, $g/\varepsilon^2 \rightharpoonup G \in H^{-1}(S^2)$), vanishing of all Taylor derivatives of order $p \ge 2L - 1$ forces $G_j = 0$ for all $j > 2L$ (by $L^2_w$-orthogonality of $T_{A_0} G_j$ and injectivity of $T_{A_0}$ on all $j \ne L$), order $p = 2L - 2$ forces $G_{2L} = \frac{2L-1}{2}(H^2)_{2L}$, and the two axial $\partial_3^{2L-4}$ equations for the zonal projection $G_{2L-2}^{\mathrm{zonal}} = \beta Z_{2L-2}(s)$ form a $2 \times 2$ incompatible system whose determinant (after eliminating $t_L(c)$ by row reduction) is
   $$
   \Delta_L(c) := \det\begin{pmatrix} f_{2L-2}(\kappa) & f_{2L}(\kappa) \\ -f'_{2L-2}(\kappa) & -f'_{2L}(\kappa) \end{pmatrix} > 0 \qquad \forall\, c \in (0, \infty),\quad \forall\, L \ge 3,
   $$
   where $f_k(\kappa) := \int_{-1}^1 \frac{s^{2L-2}}{1 + \kappa s^2} Z_k(s)\,ds$ and $Z_k$ is the degree-$k$ Legendre polynomial ($Z_k(1) = 1$).

*Proof.*
1. Put $d\nu_L(s) := (1-s^2)^L D(s)^{-1}\,ds / Z_L$ (probability measure on $[-1, 1]$). Then $t_L(c) = \int \frac{s^2/c^2}{D(s)}\,d\nu_L(s)$. Since $s^2 \mapsto \frac{s^2/c^2}{1 + (c^{-2}-1)s^2}$ is strictly increasing on $[0, 1]$ while $s^2 \mapsto 1 - s^2$ is strictly decreasing, Chebyshev's correlation inequality gives $t_{L+1}(c) < t_L(c)$ strictly for every $c > 0$.
2. For $\kappa = 0$ ($c = 1$), $f_{2L}(0) = 0$ by orthogonality while $f_{2L-2}(0) > 0$ and $-f'_{2L}(0) = \int_{-1}^1 s^{2L} Z_{2L}(s)\,ds > 0$, so $\Delta_L(1) > 0$. For $\kappa \ne 0$, write $\frac{s^{2L-2}}{1 + \kappa s^2} = (-\kappa)^{-(L-1)}\big(\frac{1}{1 + \kappa s^2} - P_{2L-4}(s)\big)$ where $P_{2L-4}$ is a polynomial of degree $2L - 4$. Since $Z_{2L-2}$ and $Z_{2L}$ are orthogonal to all polynomials of degree $< 2L - 2$,
   $$
   f_k(\kappa) = (-\kappa)^{-(L-1)} I_k(\kappa), \qquad I_k(\kappa) := \int_{-1}^1 \frac{Z_k(s)}{1 + \kappa s^2}\,ds, \qquad k \in \{2L-2, 2L\}.
   $$
   Hence $\Delta_L(c) = -f_{2L-2}(\kappa)^2 \frac{d}{d\kappa}\!\left(\frac{I_{2L}(\kappa)}{I_{2L-2}(\kappa)}\right)$.
   - **Prolate case ($c > 1$, $\kappa \in (-1, 0)$):** Put $w := (-\kappa)^{-1/2} \in (1, \infty)$ ($\frac{dw}{d\kappa} = \frac{1}{2} w^3 > 0$). By Neumann's formula, $I_{2n}(\kappa) = w \int_{-1}^1 \frac{Z_{2n}(s)}{w - s}\,ds = 2 w Q_{2n}(w) > 0$, where $Q_m$ solves $\big((w^2 - 1) Q_m'\big)' = m(m+1) Q_m$. Multiplying the $2L$-ODE by $Q_{2L-2}$, subtracting the $(2L-2)$-ODE times $Q_{2L}$, and integrating from $w$ to $\infty$ (where $(w^2-1) W \to 0$) gives
     $$
     (w^2 - 1)\big(Q'_{2L}(w) Q_{2L-2}(w) - Q_{2L}(w) Q'_{2L-2}(w)\big) = -(8L - 2)\int_w^\infty Q_{2L}(u) Q_{2L-2}(u)\,du < 0.
     $$
     Thus $\frac{d}{d\kappa}(I_{2L}/I_{2L-2}) = \frac{w^3}{2}\frac{d}{dw}(Q_{2L}/Q_{2L-2}) < 0$ and $\Delta_L(c) > 0$.
   - **Oblate case ($c < 1$, $\kappa > 0$):** Put $y := \kappa^{-1/2} \in (0, \infty)$ ($\frac{dy}{d\kappa} = -\frac{1}{2} y^3 < 0$). Define $q_{2n}(y) := (-1)^n i\, Q_{2n}(i y) = (-1)^n y \int_0^1 \frac{Z_{2n}(s)}{y^2 + s^2}\,ds \in \mathbb{R}$, so $I_{2n}(\kappa) = 2 y (-1)^n q_{2n}(y)$ and $\frac{I_{2L}(\kappa)}{I_{2L-2}(\kappa)} = -\frac{q_{2L}(y)}{q_{2L-2}(y)}$. The Legendre ODE at $w = i y$ becomes $\big((y^2 + 1) q'_{2n}\big)' = 2n(2n+1) q_{2n}$ on $(0, \infty)$, with $q_{2n}(y) \sim c_{2n} y^{-2n-1} > 0$ as $y \to \infty$. If $q_{2n}$ had a largest zero $y_0 > 0$, then $(y^2+1)q'_{2n}$ would be strictly increasing on $(y_0, \infty)$ with limit $0$ at $\infty$, forcing $q'_{2n} < 0$ on $(y_0, \infty)$ and $q_{2n}(y_0) > 0$, a contradiction; hence $q_{2n}(y) > 0$ for all $y > 0$. Applying the same Wronskian integration on $[y, \infty)$ gives
     $$
     (y^2 + 1)\big(q'_{2L}(y) q_{2L-2}(y) - q_{2L}(y) q'_{2L-2}(y)\big) = -(8L - 2)\int_y^\infty q_{2L}(u) q_{2L-2}(u)\,du < 0,
     $$
     so $\frac{d}{d\kappa}\!\left(\frac{I_{2L}}{I_{2L-2}}\right) = +\frac{y^3}{2}\frac{d}{dy}\!\left(\frac{q_{2L}}{q_{2L-2}}\right) < 0$ and therefore $\Delta_L(c) > 0$. $\square$

### Theorem 4B (Projective Physical-Sphere Transform and $t$-Independent Resonance Obstruction)
Let $E = A B$ ($A \in \mathbb{R}^{3\times 3}$ invertible, $B := A A^T > 0$) be any nondegenerate ellipsoid, and suppose $0 \ne f \in \mathcal{H}_j(S^2)$ ($j \ge 3$) lies in the first-order kernel of `#2021` `ellipsoid.md`:
$$
\Pi_{\le j-1}\!\left(\frac{p_3 f}{|p|^2}\right) = 0, \qquad \Pi_{\le j}\!\left(\frac{(p_3^2/|p|^2 - t) f}{|p|^2}\right) = 0, \qquad p = A^{-T}\omega.
$$
Define the projective pushforward $\Phi(\hat{p}) := \frac{f(A^T \hat{p})}{(\hat{p}^T B \hat{p})^{j + 1/2}}$ on the physical frequency sphere $\hat{p} \in S^2$. Then $\Phi = \sum_{\ell \equiv j} \Phi_\ell$ ($\Phi_\ell \in \mathcal{H}_\ell(S^2)$) satisfies the following **$t$-independent** necessary conditions:
1. $\Phi_\ell = 0$ for all $\ell \le j - 2$, and $\Phi_j(\hat{p}) = \operatorname{Re}\big(c(\hat{p}_1 + i\hat{p}_2)^j\big)$ for some $c \ne 0$;
2. $\Pi_{\le j-1}(\hat{p}_3^3 \Phi) = 0$ (equivalently, $\Pi_{\le j-1}(p_3^3 f / |p|^4) = 0$ on the reference sphere), which forces the degree-$(j+2)$ component to satisfy $(\Phi_{j+2})_m = 0$ for all azimuthal orders $|m| \le j - 1$.

*Proof.* Under $\omega = A^T \hat{p}/|A^T \hat{p}|$, we have $p = \hat{p}/|A^T \hat{p}|$, $|p| = (\hat{p}^T B \hat{p})^{-1/2}$, $f(\omega) = |p|^j f(A^T \hat{p})$, and Jacobian $d\sigma(\omega) = |\det A|\,|p|^3\,d\sigma(\hat{p})$. For any homogeneous polynomial $R_k(p) = |p|^k R_k(\hat{p})$, substituting into the three orthogonality relations ($f \in \mathcal{H}_j$, first kernel equation, second kernel equation) collapses all powers of $|p|$ to the identical weight $|p|^{2j+1} = (\hat{p}^T B \hat{p})^{-(j+1/2)}$, yielding:
- $\int_{S^2} R_{j-2}(\hat{p})\Phi(\hat{p})\,d\sigma = 0$ $\forall R_{j-2} \in \mathcal{P}_{j-2}^{\mathrm{hom}}$ $\implies \Phi_\ell = 0$ for $\ell \le j - 2$ (and $\Phi_j \ne 0$ by pairing with $f(A^T \hat{p}) \in \mathcal{P}_j^{\mathrm{hom}}$);
- $\int_{S^2} R_{j-1}(\hat{p}) \hat{p}_3 \Phi(\hat{p})\,d\sigma = 0$ $\forall R_{j-1} \in \mathcal{P}_{j-1}^{\mathrm{hom}}$ $\implies$ lowering of $\Phi_j$ vanishes $\implies \Phi_j = \operatorname{Re}(c(\hat{p}_1 + i\hat{p}_2)^j)$;
- $\int_{S^2} R_j(\hat{p})(\hat{p}_3^2 - t)\Phi(\hat{p})\,d\sigma = 0$ $\forall R_j \in \mathcal{P}_j^{\mathrm{hom}}$. Setting $R_j(\hat{p}) = \hat{p}_3 R_{j-1}(\hat{p})$ cancels the $t$-term by the second relation and yields $\int_{S^2} R_{j-1}(\hat{p}) \hat{p}_3^3 \Phi(\hat{p})\,d\sigma = 0$, i.e., $\Pi_{\le j-1}(\hat{p}_3^3 \Phi) = 0$. Similarly, projecting $(\hat{p}_3^2 - t)\Phi$ onto $\mathcal{H}_j$ yields $\big(\frac{1}{2j+3} - t\big)\Phi_j + \Pi_j(\hat{p}_3^2 \Phi_{j+2}) = 0$; since double lowering $\Phi_{j+2} \mapsto \Pi_j(\hat{p}_3^2 \Phi_{j+2})$ is diagonal in azimuthal order $m$ with strictly positive eigenvalues $\sqrt{\frac{((j+2)^2-m^2)((j+1)^2-m^2)}{(2j+5)(2j+3)^2(2j+1)}}$ for all $|m| \le j$, vanishing of $(\Phi_j)_m$ for $|m| \le j - 1$ forces $(\Phi_{j+2})_m = 0$ for all $|m| \le j - 1$. $\square$

---

## 6. Remaining Open Frontiers for PC-90197

The global strong Eshelby conjecture for a single eigenstress with a double eigenvalue (`PC-90197` / `EL01-R1`) remains open in full generality. Specifically, our results sharpen the open frontier to four concrete targets:
1. **Unmatched global rigidity for $t \notin (0, 1)$:** Removing the field-symmetry/moment-pairing hypothesis of Theorem 3 or the Hessian-matching/obstacle hypothesis of Theorem 2B (for example, proving $W_\Omega \ge Q_\Omega$ globally on $\mathbb{R}^3$ for $t \le 0$ without assuming $\Omega$ is an ellipsoid).
2. **Global exclusion of fat axisymmetric tori:** Ruling out bounded connected Lipschitz axisymmetric domains with $\overline{\Omega} \cap \{r = 0\} = \emptyset$ and $C_0 = \frac{1+\alpha}{2} r_*^2 > 0$ globally (beyond the thin-torus regime excluded in Theorem 3C(3)).
3. **The ellipsoid-matched gap $t \in (-1, \tfrac{1}{2})$:** Closing the interval $(-1, \tfrac{1}{2})$ in Theorem 1 without invoking the exterior obstacle inequality (note that Theorem 2B already covers $(-1, 0]$ under the obstacle or equal-volume energy comparison condition).
4. **All unaligned ellipsoids without residual exceptions:** Proving algebraically that the $t$-independent obstruction $\Pi_{\le j-1}(\hat{p}_3^3 \Phi)$ of Theorem 4B is strictly nonvanishing for *every* non-axisymmetric ellipsoid $B = A A^T$, which together with Theorem 4A would upgrade `#2398` from a residual generic set to every nondegenerate ellipsoid in $\mathbb{R}^3$.

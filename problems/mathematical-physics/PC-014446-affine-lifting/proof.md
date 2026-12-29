# Lifting a prescribed singular affine map for local products of regular, elliptic, and simple focus fibers

**Claim status:** Partial result for PC-14446 (not a full solution for general singular Lagrangian fibrations).

## Scope, prior work, and what is new

### Headline result (partial) and what is not covered

For proper singular Lagrangian fibrations over a paracompact smooth manifold with corners $B$ whose saturated local germs are **local symplectic products** of regular action-angle factors, standard elliptic factors, and four-dimensional **singly pinched** focus-focus factors, **every prescribed smooth stratified integral-affine isomorphism $h$ lifts locally** on saturated neighborhoods—even when $h$ couples distinct factors across intersecting nodal strata (Sections 1–2). Identifying the local automorphism sheaf over the identity as $\mathcal G = \mathcal Z^1/j_*\Lambda$ (Section 3) plugs directly into N. T. Zung's global classification framework (`arXiv:math/0010181`), where the sole global obstruction to lifting $h$ is **Zung's Lagrangian class** in $H^1(B, \mathcal Z^1/j_*\Lambda)$. In dimension four, a direct locally finite dual-tree cochain argument (Section 4) shows that this obstruction vanishes for every noncompact surface base or surface base with nonempty boundary, without finite-type restrictions or bounds on the locally finite set of simple nodes.

**What is not covered by this partial result:**
- **Hyperbolic singularities** (any Williamson type containing hyperbolic blocks).
- **Degenerate (non-Williamson / non-Morse–Bott) singularities**.
- **Multiply pinched focus-focus fibers** ($k \ge 2$ focus-focus critical points on a single singular fiber), which carry additional local symplectic invariants not determined by the singular integral-affine base alone.
- **Germs that are not local symplectic products**, including specifically (in dimension $2n \ge 6$) **focus-regular germs** whose local action $S(x,y,I) + K(x+iy)$ has a **$y$-linear term that varies with the regular action $I$** (i.e., $\partial_y S(0,0,I)$ is nonconstant in $I$).

### Prior work credited and exact new contribution

- **Global obstruction, exact sequence, and realization (prior work):** The global difference class in $H^1(B, \mathcal Z^1/j_*\Lambda)$ is **N. T. Zung's Lagrangian class** (*Symplectic Topology of Integrable Hamiltonian Systems, II: Topological Classification*, `arXiv:math/0010181`). Zung's **Theorems 1.5 and 4.7** already prove that two roughly symplectically equivalent integrable systems are globally symplectically equivalent if and only if they have the same Lagrangian class in $H^1(O, \mathcal Z^1/\mathcal R)$ with respect to a common reference system, and **Sections 2.3 and 4.5** already establish the exact sequence (2) and the realization of every cohomology class in $H^1(O, \mathcal Z^1/\mathcal R)$.
- **Four-dimensional vanishing over 1D-homotopy bases (prior work):** In the four-dimensional almost-toric setting, **M. Symington** (`arXiv:math/0210033`, Introduction) already stated that the Lagrangian (Chern) class vanishes—and hence the base determines the manifold—whenever the base has the homotopy type of a one-dimensional complex (see also **N. C. Leung and M. Symington**, `arXiv:math/0312165`, Proposition 3.4 and the discussion and Corollary immediately following it).
- **Four-dimensional simple-focus action normal form (prior work):** Equation (3) and the flat-remainder analysis in dimension four follow the standard Vũ Ngọc normal form as used by **Pelayo and Tang** (`arXiv:1803.00998`) and **Tang** (`arXiv:2401.10881`, equation (3.4)).
- **What is new in this note:**
  1. **Local lifting across crossing simple-focus strata in higher-dimensional product models (Sections 1–2):** Showing that a *coupled* prescribed smooth stratified integral-affine isomorphism $h$ on a local symplectic product of regular, elliptic, and multiple simple-focus factors reduces to a coupled flat perturbation $(I,e,x,y)\mapsto(I,e,x,g)$ with each $g_i - y_i$ flat on its branch $x_i = y_i = 0$, and lifting all coupled flat remainders simultaneously via the explicit time-dependent Hamiltonian $H_t = -\sum_i b_i(t,I,e,x,y)\log|u_i|$ (Eq. (4)), followed by saturated extension from a local product box across the full singular fiber.
  2. **Explicit automorphism sheaf verification for the local product class (Section 3):** Checking directly that $\mathcal G = \mathcal Z^1/j_*\Lambda$ (matching Zung's period sheaf $\mathcal R$ with $j_*\Lambda$) across elliptic corners and crossing simple-focus strata, thereby feeding these product models directly into Zung's global classification theorem.
  3. **Unrestricted-support dual-tree cochain proof for arbitrary noncompact or bounded surface bases (Section 4):** Extending the 1D-homotopy vanishing statement directly via locally finite triangulations and unrestricted cochains to arbitrary (possibly infinite-type) noncompact surfaces or surfaces with boundary carrying locally finite sets of distinct simple nodes.

## The criterion and the local-product class

Write $\pi:M\to B$ for the connected-leaf projection. In full generality there is a local and a global test. For any specified base isomorphism $h$, compare the two **saturated symplectic germs** over each base point, requiring the comparison to cover $h$. If local comparisons exist (so the two systems are *roughly symplectically equivalent* over $h$ in Zung's terminology), let $\mathcal G$ denote the sheaf of symplectomorphisms of the first system over the identity. The transition maps $g_{ab}=f_a^{-1}f_b$ of any cover by such comparisons define a class in $\check H^1(B,\mathcal G)$ (as a pointed set in general). A global lift exists if and only if this class is neutral: modifying local comparisons on the right by local automorphisms acts by coboundaries, and neutrality is precisely the condition that they can be adjusted to agree on a refinement.

We now specialize to a local-product class on which the local lifting condition can be verified directly from the smooth stratified base and Zung's global obstruction lives in the abelian sheaf cohomology group $H^1(B,\mathcal Z^1/j_*\Lambda)$.

**Structural assumptions (local-product class).** The base $B$ is a paracompact smooth manifold with corners. The projection $\pi$ is proper over $B$. In a saturated neighborhood of each fiber, assume a **smooth symplectic product model** (allowing restriction to a smaller base neighborhood) whose factors are of the following three kinds only:

* Regular action-angle factors.
* Standard elliptic factors with moment $e=|z|^2/2$ and period $2\pi$.
* Four-dimensional **simple** (singly pinched) focus-focus fibrations, each with a single pinched torus over its central value and no other singularities there, with smooth base chart given by Eliasson values so that the regular part of the central fiber is a single cylinder.

(Hyperbolic singularities, degenerate singularities, multiply pinched fibers, and non-product coupled germs—such as dimension $\ge 6$ focus-regular germs with an $I$-dependent $y$-linear term in $S(x,y,I)$—are **excluded** by these assumptions.)

Products are local, with arbitrary symplectic transitions between charts. Equip $B$ with its smooth stratified structure, the regular period lattice $\Lambda$, and the elliptic faces and nodal branches. An isomorphism $h:(B,\mathcal A)\to(B',\mathcal A')$ is a smooth diffeomorphism (smooth across the singular strata as well), integral-affine on the regular stratum $B_r$, and matching the strata. Equivalently, one may use the sheaf of smooth local action functions with the same smooth structure and strata, since on regular charts its differentials recover the lattice. Use time-one periods for $\Lambda$, so it includes the factor $2\pi$ in standard actions. Let $j:B_r\hookrightarrow B$ be inclusion of the regular stratum and $\mathcal Z^1$ the sheaf of smooth closed one-forms on $B$.

**Theorem (Local lifting for product models + Zung's global Lagrangian class).** Under the structural assumptions above, every prescribed smooth stratified integral-affine isomorphism $h$ lifts locally on saturated sets. Identifying the automorphism sheaf over the identity as $\mathcal G = \mathcal Z^1/j_*\Lambda$ (so Zung's period sheaf $\mathcal R$ equals $j_*\Lambda$), the sole global obstruction to lifting $h$ is **Zung's Lagrangian class** (`arXiv:math/0010181`, Theorems 1.5 and 4.7) in

$$
 \mathcal D(B)=H^1(B,\mathcal Z^1/j_*\Lambda).
$$

A global lift exists if and only if this class vanishes. In particular, every such $h$ lifts if

$$
 H^2(B,j_*\Lambda)=0,\qquad
 H^1(B,j_*\Lambda)\longrightarrow H^2(B;\mathbb R)
 \ \text{is onto}.
 \tag{1}
$$

In the second condition the map factors through $H^1(B,\mathcal Z^1)\cong H^2(B;\mathbb R)$; vanishing of both degree-two groups $H^2(B,j_*\Lambda)$ and $H^2(B;\mathbb R)$ is therefore sufficient. More precisely, as in Zung (`arXiv:math/0010181`, Sections 2.3 and 4.5), $\mathcal D(B)$ sits in the short exact sequence

$$
 0\to\operatorname{coker}\big[H^1(B,j_*\Lambda)\to H^2(B;\mathbb R)\big]
 \to\mathcal D(B)
 \to\ker\big[H^2(B,j_*\Lambda)\to H^3(B;\mathbb R)\big]\to0.
 \tag{2}
$$

As shown in Zung (`arXiv:math/0010181`, Section 4.5), every class in $\mathcal D(B)$ is realized by regluing a reference system over the identity on $B$. Hence vanishing of both outer terms in (2) is necessary and sufficient for **universal** lifting in this local-product class over a fixed realized base (including lifting the identity between any two realizations). For a specific pair of systems, only their relative Lagrangian class matters.

**Surface consequence (dimension four).** In dimension four, for systems in this local-product class (regular, elliptic, and singly pinched focus fibers), every prescribed smooth stratified affine isomorphism lifts if $B$ is a noncompact surface or a surface with nonempty boundary. This recovers the almost-toric vanishing statement for bases with the homotopy type of a one-dimensional complex (Symington, `arXiv:math/0210033`, Introduction; Leung and Symington, `arXiv:math/0312165`, after Proposition 3.4) and confirms via an explicit unrestricted-support cochain proof (Section 4) that no finite-type assumption on the surface or bound on the locally finite number of distinct simple nodes is required (and distinct nodes may have arbitrary invariant directions). For systems presented by two global integrals giving local base coordinates in these models, a closed surface without boundary is already excluded because the induced map to $\mathbb R^2$ would have compact, open, nonempty image.

## 1. What the affine map does at crossing nodes

Center the regular actions $I$ at the chosen fiber. Index focus factors by $i$ and use local canonical position and momentum vectors $u_i,v_i\in\mathbb R^2$ at their critical points. Put

$$
 x_i=u_{i1}v_{i2}-u_{i2}v_{i1},\qquad y_i=u_i\cdot v_i,\qquad
 z_i=x_i+\mathrm i y_i .
$$

The $x_i$ flow rotates both vectors, the $y_i$ flow expands $u_i$ and contracts $v_i$, and $|z_i|=|u_i||v_i|$. Because the germ is a **local symplectic product**, the standard simple-focus action formula on a slit disk gives the actions $x_i$ and

$$
 A_i=S_i(x_i,y_i)+K(z_i),\qquad
 K(z)=-\operatorname{Im}(z\log z-z)/(2\pi),
 \tag{3}
$$

with $S_i$ smooth and depending only on $(x_i,y_i)$ (up to choice of signs, branch, and additive constants; see Tang, `arXiv:2401.10881`, equation (3.4) for one pinch). Note explicitly that the absence of $I$-dependence in $S_i$ is where the local-product assumption enters; non-product focus-regular germs with $S(x,y,I)$ having an $I$-dependent $y$-linear term are discussed in Section 5. In the product, the pairs $(x_i,A_i)$ together with $I$ and the elliptic actions $e$ form a basis of local actions.

Reorder branches according to $h$. Around the $i$th nodal branch, the image line of the monodromy minus the identity is the primitive $dx_i$ direction. Conjugacy maps this primitive generator to $\pm dx_i$. Since $x_i=0$ on the branch, $h^*x'_i=\pm x_i$. The primitive defining functions of elliptic faces similarly give $h^*e'_a=e_a$ after reordering, using positivity. The joint monodromy invariants are spanned over $\mathbb Z$ (in action units) by the differentials of $x,e,I$. Hence

$$
 h^*I'=U I+V x+W e
$$

with $U\in\mathrm{GL}(r,\mathbb Z)$ unimodular and $V,W$ integral matrices. For each $A_i'$, its pullback on a sector has zero coefficient of $A_j$ for $j\ne i$ by invariance around the $j$th branch, coefficient $\pm 1$ on $A_i$ by unimodularity, and remaining terms integral linear in $I,x,e$ plus a constant.

All of these elementary coordinate changes—except the as-yet-unknown hyperbolic components $g_i = h^*y'_i$—can be realized symplectically within the critical charts. Simultaneous reflection of $u_i,v_i$ in a common line flips $x_i$ only; the canonical interchange $(u_i,v_i)\mapsto(v_i,-u_i)$ flips $y_i$ only. Choose these signs so that $x'_i=x_i$ and $g_i=h^*y'_i$ has positive $\partial_{y_i}$ derivative at the center (possible because $h$ maps the branch diffeomorphically). In the new coordinates the actions still satisfy (3). A unimodular regular change $I\mapsto U I$ uses $(U^{-1})^T$ on regular angles $\theta$. For an integral regular shift $I\mapsto I+D J$ with $J=(x,e)$, keep $\theta$ fixed and flow the $J$-factors by times $-D^T\theta$; these are well-defined periodic rotations, and in action-angle coordinates this is the inverse-transpose angle shift, hence symplectic by density. Composing with these exact symplectic realizations reduces the remaining critical-chart map to

$$
 (I,e,x,y)\mapsto (I,e,x,g).
$$

We now show that for each $i$, the remainder $g_i - y_i$ is **flat** (vanishes to infinite order) on the entire branch $x_i=y_i=0$. Fix the other coordinates off their singular strata and take a transverse ray $(x_i,y_i)=t(a,b)$, $t>0$. Since $g_i$ vanishes on the branch and the normal differential is invertible, $z'_i/t$ has a nonzero smooth limit as $t\to 0^+$. In (3), the nonsmooth contribution along this ray is precisely $-g_i\log t/(2\pi)$ modulo functions smooth on $[0,\varepsilon)$. Comparing with $\pm A_i$ shows that $(g_i\mp y_i)\log t$ is smooth from the right at $t=0$. Any first nonzero Taylor coefficient would contradict smoothness at that order. Positivity of $\partial_{y_i} g_i$ selects the plus sign. Varying the ray $(a,b)$ shows that every normal Taylor coefficient of $g_i-y_i$ vanishes; continuity and tangential differentiation extend flatness across all crossings and elliptic corners.

## 2. Lifting the coupled flat remainders and saturating

Define the isotopy $h_t=(I,e,x,y+t(g-y))$ for $0\le t\le 1$ on a sufficiently small chart. Because $Dh_t$ is the identity at the center, $h_t$ is a smooth family of local diffeomorphisms. The $y_i$ component $b_i(t,\cdot)$ of $\dot h_t\circ h_t^{-1}$ is flat on the $i$th branch $x_i=y_i=0$ (while depending smoothly on all coordinates $I,e,x,y$, including the other focus variables). In the critical chart, take the time-dependent Hamiltonian

$$
 H_t=-\sum_i b_i(t,I,e,x,y)\log |u_i|.
 \tag{4}
$$

Each summand extends smoothly by zero across $u_i=0$: on bounded coordinate boxes, flatness of $b_i$ on $x_i=y_i=0$ together with $|z_i|=|u_i||v_i|$ bounds all partial derivatives of $b_i$ by arbitrary powers of $|u_i||v_i|$, absorbing every differentiated logarithm. With Hamilton's equations $\dot u=\partial_v H$, $\dot v=-\partial_u H$ (so $\dot f = \{f,H\}$), each coefficient $b_i$ is a function of the Poisson-commuting base actions $(I,e,x,y)$ and therefore commutes with all of them, even with arbitrary coupling among factors. Direct calculation yields $\dot y_i = b_i$ while all $x,e,I$ remain fixed (verified symbolically in exact rational arithmetic for two coupled crossing focus branches in `verify.py`). Thus the time-one flow lifts the residual diffeomorphism $(I,e,x,y)\mapsto(I,e,x,g)$ on a smaller critical chart; existence up to $t=1$ holds after shrinking around the compact central critical orbit fixed by (4).

**Saturation across the full fiber.** A critical chart covers only a neighborhood of the critical locus inside a pinched fiber. Choose a product box with small $|u_i|,|v_i|$, full regular angle tori, and small elliptic disks inside the local lift domain. Its intersection with every nearby regular fiber is connected: in each focus factor the box cuts a regular fiber in an annulus of $u_i$ with $v_i$ uniquely determined. On this intersection the symplectic lift intertwines translations by base covectors with translations by $(Dh)^{-T}$. Equality of action lattices gives a unique equivariant extension to the full regular torus, agreeing on the intersection by connectedness.

Near a singular fiber, the commuting flows of base coordinates are complete on each compact fiber, and their translates of the product box cover the entire central fiber: in each focus factor the central fiber has two orbits (the critical point and the regular cylinder) and the box meets both, and similarly for the regular and elliptic factors. By properness, after shrinking the base neighborhood, finitely many such translates cover all nearby fibers. On each translate, extend the lift by conjugating the flow of a linear combination $f$ of base coordinates to the flow of $f\circ h^{-1}$. This produces smooth local symplectomorphisms that agree on every overlap because they agree on the dense regular preimage by uniqueness of the torus extension. Applying the same construction to $h^{-1}$ on a smaller target box inside the image yields the inverse by density. Thus the prescribed $h$ lifts to a fiberwise symplectomorphism on a saturated neighborhood.

## 3. Automorphism sheaf and Zung's global classification

Translation by a smooth closed one-form on $B$ defines a fiberwise symplectomorphism over the identity (locally generated by a pullback Hamiltonian from the base). Conversely, any fiberwise symplectomorphism over the identity commutes with all base-coordinate flows and restricts on each regular torus to a translation. We verify that in our local-product class it admits a smooth closed one-form representative across all elliptic faces and crossing simple-focus strata.

Near the chosen fiber, choose a smooth section through a regular point of the central cylinder in each focus factor and a fixed angle in the regular factors, while temporarily retaining all elliptic disk coordinates. The automorphism preserves the stabilizer of base flows, hence maps the chosen reference point to the same product orbit (in each central focus, the critical point has a two-dimensional stabilizer whereas the cylinder has a one-dimensional stabilizer). Composing with a constant-time base translation fixes the reference point.

For nearby fibers, the translations in the regular and focus factors acquire small smooth time coordinates on this slice by the inverse function theorem at the regular points of those factors. Invariance under independent elliptic rotations makes them smooth functions of the squared elliptic radii $e_a=|z_a|^2/2$ and the remaining base variables. Equivariance implies that each elliptic output coordinate equals the input coordinate multiplied by a smooth modulus-one function of those same variables: restricting each disk to its real diameter, the output is odd in its own diameter variable (so dividing by that variable gives a smooth even function) and even in all other diameter variables; the smooth even-function lemma with parameters yields smooth functions of the squared variables up to the faces, and rotations recover the formula on the full disks. Choosing local smooth arguments yields smooth translation times for all factors. On regular tori, agreement extends from the slice by commutation; closedness of the representing one-form follows from the standard action-angle symplectic condition and density, and undoing the initial constant translation preserves closedness.

By density, the kernel consists of smooth regular periods extending across the singular strata. Because joint monodromy invariants are spanned over $\mathbb Z$ by the smooth periods $2\pi\,dI, 2\pi\,de, 2\pi\,dx$, this kernel is precisely $j_*\Lambda$. Hence $\mathcal G = \mathcal Z^1/j_*\Lambda$ as sheaves, identifying Zung's period sheaf $\mathcal R$ with $j_*\Lambda$.

With this sheaf identification established for the local-product class, the global step follows **N. T. Zung** (`arXiv:math/0010181`): the transition cocycle of local saturated lifts defines **Zung's Lagrangian class** in $H^1(B,\mathcal Z^1/j_*\Lambda)$, which is the complete global obstruction to lifting $h$ (Zung, Theorems 1.5 and 4.7). The short exact sequence $0\to j_*\Lambda\to\mathcal Z^1\to\mathcal Z^1/j_*\Lambda\to 0$, combined with $H^k(B,\mathcal Z^1)\cong H^{k+1}(B;\mathbb R)$ (via the fine sheaf of smooth functions and the local Poincaré lemma, valid on manifolds with corners), yields the exact sequence (2), and every cohomology class in $H^1(B,\mathcal Z^1/j_*\Lambda)$ is realized by regluing local charts over the identity on $B$ (Zung, Sections 2.3 and 4.5). The glued space is Hausdorff by the Hausdorff base and local-model topology, properness is local on $B$, and any global commuting functions descend unchanged because they are constant on connected leaves.

## 4. Unrestricted-support proof of vanishing for surface bases

In the four-dimensional almost-toric setting, M. Symington (`arXiv:math/0210033`, Introduction) and N. C. Leung and M. Symington (`arXiv:math/0312165`, after Proposition 3.4) already observed that the Lagrangian class vanishes whenever the surface base has the homotopy type of a zero- or one-dimensional complex. The direct cochain argument below verifies both $H^2(B, j_*\Lambda) = 0$ and $H^2(B;\mathbb R) = 0$ for arbitrary (possibly infinite-type) noncompact surfaces or surfaces with nonempty boundary containing any locally finite set of distinct simple nodes.

Choose a locally finite triangulation of $B$ with the discrete locally finite node set contained in the vertices and $\partial B$ a subcomplex. Away from the nodes, $j_*\Lambda$ is a local system all the way to $\partial B$. Filtering by closed skeleta, the sheaf is constant on each open cell, so the relative contribution of an open cell is its compactly supported cohomology, concentrated in its dimension. Because the closed cells form a locally finite family and cohomology here uses unrestricted supports, we take direct products over cells. By excision near an edge interior, the differential from edge cochains to triangle cochains is ordinary signed incidence with coefficient transport, so $H^2(B, j_*\Lambda)$ is the cokernel of this edge-to-triangle coboundary map; the modified stalks at nodal vertices do not affect this top cokernel.

Every edge-to-triangle transport is an isomorphism. Choose a spanning tree in the dual graph of triangles (connecting adjacent triangles across interior edges). If the dual graph is finite, $\partial B \neq \emptyset$ implies some triangle has a boundary edge; root the spanning tree there and solve arbitrary prescribed triangle values inward from the leaves, using the boundary edge at the root. If the dual graph is infinite, root the spanning tree anywhere: first solve every finite descendant subtree inward toward its parent; on the remaining infinite subtree, local finiteness ensures every vertex has at least one infinite descendant branch, so starting at the root we solve the equation at each vertex using one such child edge while setting unassigned child edges to zero. Setting all non-tree edges to zero gives a well-defined unrestricted edge cochain solving every triangle equation. The identical proof with constant $\mathbb R$ coefficients yields $H^2(B;\mathbb R) = 0$. By (1), $\mathcal D(B) = 0$.

## 5. Limits of base determination and uncovered singularity classes

Even without singularities, global topology matters: take $B=\mathbb R^3\setminus\{0\}$ and $M=B\times T^3$ equipped with $\omega_0=\sum dI_i\wedge d\theta_i$ versus $\omega_1=\omega_0+\pi^*(\rho^*\sigma)$, where $\rho:B\to S^2$ is radial projection and $\sigma$ is an area form on $S^2$. Both systems share the same regular action lattice, compact connected fibers, and global commuting integrals $I_i$, yet $\omega_0$ is exact while $\omega_1$ has nonzero integral over a fixed-angle $S^2$, realizing a nontrivial Zung Lagrangian class in $H^2(B;\mathbb R) \subset \mathcal D(B)$. Taking a product with a standard elliptic plane preserves the obstruction in the presence of singular fibers.

Equally important are the **local singularity classes not covered** by the Theorem above:

1. **Multiply pinched focus-focus fibers ($k \ge 2$):** As proved by Pelayo and Tang (`arXiv:1803.00998`) and Tang (`arXiv:2401.10881`), a focus-focus fiber with multiple pinches carries independent local symplectic invariants (multiple Taylor series / twist data) that are not determined by the singular integral-affine base alone; Tang gives explicit multiple-pinch counterexamples with isomorphic singular affine bases but non-symplectomorphic saturated neighborhoods.
2. **Hyperbolic and degenerate singularities:** Hyperbolic blocks (such as hyperbolic-regular or hyperbolic-elliptic singularities) introduce separatrices, possibly disconnected/non-trivial fiber topology and local gluing invariants not captured by our product-model local lifting or elliptic/focus automorphism calculation; degenerate (non-Williamson) singularities lack the Eliasson normal form altogether.
3. **Non-product local germs, including coupled focus-regular germs in dimension $\ge 6$:** Our local lifting proof in Sections 1–2 relies crucially on the assumption that each local germ is a **symplectic product** of 4D simple-focus, elliptic, and regular factors, so that in equation (3) the smooth part $S_i(x_i,y_i)$ of the focus action depends only on $(x_i,y_i)$. In dimension $2n \ge 6$, a general nondegenerate **focus-regular** germ has local action of the form $A = S(x,y,I) + K(x+iy)$, where the smooth part $S(x,y,I)$ can depend on the regular action $I$—in particular, its **$y$-linear term $\partial_y S(0,0,I)\,y$ can vary with $I$**. Such a germ is **not** locally symplectomorphic to a symplectic product of a 4D simple focus and a regular factor: the $I$-dependent $y$-linear coefficient encodes genuine local symplectic coupling between the focus fiber and the regular parameters (affecting the smooth dependence of action periods on $I$) and is not handled by our Section 1–2 reduction.
4. **Transverse smooth structure:** Even within the local-product class, dropping the smooth structure transverse to the singular strata invalidates the Taylor-expansion/logarithmic flatness comparison in Section 1.

Determining necessary and sufficient base-only lifting conditions across these excluded classes (hyperbolic, degenerate, multiply pinched, and non-product coupled germs in dimension $\ge 6$) remains open.

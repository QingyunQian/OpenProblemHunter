# Lifting a prescribed singular affine map

## The criterion and a class on which it is effective

Write $\pi:M\to B$ for the connected-leaf projection. In the generality of the question there is a local and a global test. For any specified base isomorphism $h$, compare the two **saturated symplectic germs** over each base point, requiring the comparison to cover exactly $h$. If the comparisons exist, let $\mathcal G$ denote the sheaf of symplectomorphisms of the first system over the identity. The transition maps $g_{ab}=f_a^{-1}f_b$ of any cover by such comparisons give a class in $\check H^1(B,\mathcal G)$, taken as a pointed set if necessary. A lift exists exactly when this class is neutral. Indeed a change of local comparisons multiplies them on the right by local automorphisms, and neutrality is exactly the condition allowing them to agree after such changes on a refinement.

Here is a version testing the local condition directly on the base and computing the global obstruction in abelian cohomology. It includes intersecting nodal strata and requires no common circle action.

**Structural assumptions.** The base is a paracompact smooth manifold with corners. The projection is proper over the base. In a saturated neighborhood of each fiber assume a smooth symplectic product model with factors of the following kinds, allowing restriction to a smaller base neighborhood.

* Regular action-angle factors.
* Standard elliptic factors with moment $e=|z|^2/2$ and period $2\pi$.
* Four-dimensional simple focus-focus fibrations, each with one pinched torus over its central value and no other singularities there. The smooth base chart of each is given by Eliasson values. The regular part of the central fiber is a single cylinder.

Products are local, with arbitrary transitions. Use the smooth stratified base with the regular period lattice and the elliptic faces and nodal branches. An isomorphism is a smooth diffeomorphism at the singularities as well, integral affine on the regular stratum and matching those strata. Equivalently one may use the sheaf of smooth local action functions with the same smooth structure and strata, since on regular charts its differentials recover the lattice. Use time-one periods for the lattice $\Lambda$, so it contains the factor $2\pi$ in standard actions. Let $j:B_r\hookrightarrow B$ be regular inclusion and $\mathcal Z^1$ the sheaf of smooth closed one-forms on $B$.

**Theorem.** Under these assumptions every prescribed such $h$ lifts locally on saturated sets. The sole global difference class lies in

$$
 \mathcal D(B)=H^1(B,\mathcal Z^1/j_*\Lambda).
$$

It must vanish and this suffices. In particular every such map lifts if

$$
 H^2(B,j_*\Lambda)=0,\qquad
 H^1(B,j_*\Lambda)\longrightarrow H^2(B;\mathbb R)
 \ \text{is onto}.
 \tag{1}
$$

In the second test the arrow goes through $H^1(B,\mathcal Z^1)$. It suffices that the two degree-two groups vanish. More precisely the group of possible differences fits into

$$
 0\to\operatorname{coker}\big[H^1(B,j_*\Lambda)\to H^2(B;\mathbb R)\big]
 \to\mathcal D(B)
 \to\ker\big[H^2(B,j_*\Lambda)\to H^3(B;\mathbb R)\big]\to0.
 \tag{2}
$$

Every class is realized by regluing one system over the identity on its base. Thus vanishing of both outer terms in (2) is necessary and sufficient for **universal** lifting in this class over a fixed realized base, including lifting its identity between any two realizations. For a pair of systems only the specific class matters.

**Surface consequence.** In dimension four, with these regular, elliptic and singly pinched fibers, every prescribed smooth stratified affine isomorphism lifts if the base is noncompact or has nonempty boundary. Distinct nodes can have different invariant directions. No finite-type assumption on the surface or bound on the locally finite number of nodes is needed. For systems presented by two global integrals which give local base coordinates in these models, a closed surface without boundary is already impossible. Its induced map to $\mathbb R^2$ would have compact open nonempty image. This includes a leaf projection with several components over a momentum value provided the hypotheses hold on the connected-leaf space.

## 1. What the affine map does at crossing nodes

Center the regular actions $I$ at the chosen fiber. Index focuses by $i$ and use local canonical position and momentum vectors $u_i,v_i\in\mathbb R^2$ at their critical points. Put

$$
 x_i=u_{i1}v_{i2}-u_{i2}v_{i1},\qquad y_i=u_i\cdot v_i,\qquad
 z_i=x_i+\mathrm i y_i .
$$

The $x_i$ flow rotates both vectors, the $y_i$ flow expands $u_i$ and contracts $v_i$, and $|z_i|=|u_i||v_i|$. The standard simple-focus action formula on a slit disk gives the actions $x_i$ and

$$
 A_i=S_i(x_i,y_i)+K(z_i),\qquad
 K(z)=-\operatorname{Im}(z\log z-z)/(2\pi),
 \tag{3}
$$

with $S_i$ smooth and freedom to choose signs, branch and additive constants. See Tang, equation (3.4), with one pinch. The essential properties are the unit shear around each node and the common logarithmic term. We use (3) as a local normal form input. In the product these pairs, $I$ and the elliptic $e$, give a basis of actions.

Reorder branches according to $h$. Around the $i$th branch the image line of the monodromy minus the identity is the primitive $dx_i$ direction. Conjugacy sends the primitive generator to one of the two primitive generators. Since $x_i=0$ on the branch, $h^*x'_i=\pm x_i$. The primitive defining functions of elliptic faces similarly give $h^*e'_a=e_a$ after reordering, using positivity. The joint monodromy invariants are spanned over the integers in action units by the differentials of $x,e,I$. Hence

$$
 h^*I'=U I+V x+W e
$$

with $U$ unimodular and $V,W$ integral. For each $A_i'$ its pullback on a sector has no coefficient of $A_j$ for $j\ne i$ by invariance around that branch. Its coefficient of $A_i$ is $\pm1$ by unimodularity. Its other terms are integral linear in $I,x,e$ plus a constant.

These elementary coordinate changes except for the as yet unknown hyperbolic components can be realized within the critical charts. Simultaneous reflection of $u,v$ in a common line flips $x$ only. The canonical interchange $(u,v)\mapsto(v,-u)$ flips $y$ only. Choose these signs so that $x'_i=x_i$ and $g_i=h^*y'_i$ has positive $y_i$ derivative at the center, possible since $h$ maps the branch diffeomorphically. The actions in new coordinates again have (3), by the same normal form. A unimodular regular change uses inverse transpose on angles. For an integral regular shift $I\mapsto I+D J$ with $J=(x,e)$, keep the regular angles $\theta$ fixed and flow the $J$-factors by times $-D^t\theta$. These are well-defined periodic rotations. In action-angle coordinates this is the inverse-transpose angle change, so it is symplectic by density. This realizes the displayed regular change by composition. In particular it is permissible to reduce the critical-chart map still to be lifted to

$$
 (I,e,x,y)\mapsto (I,e,x,g).
$$

For each $i$, $g_i-y_i$ is flat on the whole branch $x_i=y_i=0$. Indeed first fix the other coordinates off their singular strata and take a transverse ray $(x_i,y_i)=t(a,b)$, $t>0$. Since $g_i$ vanishes on the branch and the normal differential is invertible, $z'_i/t$ has a nonzero smooth limit. In (3) the nonsmooth contribution along this ray is exactly $-g_i\log t/(2\pi)$ modulo functions smooth from the right. Comparing to $\pm A_i$ gives that $(g_i\mp y_i)\log t$ is smooth there. A first nonzero Taylor coefficient would contradict smoothness at that order. Positivity of the derivative selects the plus sign. Varying the ray shows that every normal Taylor coefficient of $g_i-y_i$ vanishes. Continuity and tangential differentiation give the assertion including crossings and corners.

## 2. Lifting the coupled flat remainders and saturating

Use $h_t=(I,e,x,y+t(g-y))$ for $0\le t\le1$ in a sufficiently small chart. It is a family of local diffeomorphisms because its differential at the center is the identity. The $y_i$ component $b_i(t,\cdot)$ of $\dot h_t\circ h_t^{-1}$ is flat on the corresponding branch. In the critical chart take the time-dependent Hamiltonian

$$
 H_t=-\sum_i b_i(t,I,e,x,y)\log |u_i|.
 \tag{4}
$$

Each summand extends smoothly by zero at $u_i=0$. On bounded coordinate boxes the chain rule and Taylor estimates bound derivatives of its coefficient by arbitrary powers of $|u_i||v_i|$. This absorbs every differentiated logarithm. With $\dot u=\partial_v H$, $\dot v=-\partial_u H$, the brackets give $\dot y_i=b_i$, while all $x,e,I$ remain fixed. The coefficients commute with the base functions even with arbitrary dependence on the other factors. Thus the time-one map lifts the residual diffeomorphism on a smaller critical chart. Existence up to time one follows by shrinking about the compact central critical orbit fixed by (4).

Here is the saturation argument, needed because a critical chart covers only part of a pinched fiber. Choose a product box with small $|u_i|,|v_i|$, full regular angle tori and small elliptic disks inside the local lift domain. The intersection with each nearby regular fiber is connected. In each focus factor the choices are an annulus of $u_i$ with $v_i$ uniquely determined. On this intersection the symplectic lift intertwines translation by base covectors with translation by $(Dh)^{-t}$. Equality of lattices gives a unique equivariant extension to the entire regular torus, agreeing throughout the intersection by connectedness.

Near a singular fiber the commuting flows of base coordinates are complete on each compact fiber. Their translates of the box cover the whole fiber. Indeed each focus at its central value has two orbits, the critical point and the remaining cylinder, and the box meets both. All other factors have the same transitivity on each orbit type, and the flows span the tangent to each of these product orbits. After shrinking, this also covers the neighboring fibers by properness. On a translate, extend by conjugating a flow of a linear combination $f$ of base coordinates to the flow of $f\circ h^{-1}$. This defines smooth symplectic local maps. On every overlap they agree on the dense regular preimage by the unique torus extension, hence everywhere. The same construction for the inverse, using a smaller target box inside the image, gives the inverse by density. Thus the **given** $h$ lifts on a saturated neighborhood.

## 3. Computing the automorphisms

Translation by a smooth closed one-form gives a symplectomorphism over the identity, locally by a Hamiltonian from the base. Conversely any symplectomorphism over the identity commutes with these flows and on each regular torus is a translation. It has a local smooth one-form representative across the singularities as follows.

Near the chosen fiber, in each focus factor take a smooth section through a regular point of its central cylinder. Include one fixed regular angle for the regular factors. Temporarily allow all elliptic disk coordinates. The automorphism maps the chosen reference point to the same product orbit, since it preserves the stabilizer for base flows. In a central focus the critical point has the full two-dimensional stabilizer, whereas the cylinder does not. Compose with a constant-time base translation to make the reference point fixed.

For nearby values the translations in regular and focus factors now have small smooth time coordinates on this slice by the inverse function theorem at the regular points of those factors. They are invariant under independent elliptic rotations and thus smooth functions of the squared radii and the other base variables. The elliptic output coordinate is the corresponding input coordinate times a smooth function of these same variables, of modulus one, by equivariance. Explicitly restrict each disk to its real diameter. In the corresponding diameter variable the output is odd, so division by that variable is smooth and even. All other diameter variables are even by invariance. The smooth even-function lemma with parameters yields smooth functions of squared variables up to the faces (Taylor expansion to arbitrarily high order gives all one-sided derivatives). Rotations recover the asserted formulas. Choose local smooth arguments. This gives the desired smooth times for every factor. On regular tori agreement extends from the slice by commutation. The representing one-form is closed by the ordinary action-angle symplectic condition and density. Undoing the initial constant translation preserves closedness.

The kernel consists of smooth regular periods extended across the strata, by density. This is exactly $j_*\Lambda$ since joint monodromy invariants are generated by the smooth periods $2\pi\,dI,2\pi\,de,2\pi\,dx$. Therefore $\mathcal G=\mathcal Z^1/j_*\Lambda$ as sheaves. The descent test at the start now gives the asserted abelian class. The exact sequence with these two sheaves gives (2) using the fine sheaf of smooth functions and the local Poincaré lemma, also valid in corners. Any cocycle of these automorphisms glues copies of the original local projections and symplectic forms. The resulting space is Hausdorff by the Hausdorff base and local bundle-of-models description, and properness over the base is local. The original global commuting functions, when present, descend unchanged since they are constant on connected leaves. This proves realizability and the universal criterion.

## 4. Why the surface obstruction vanishes

Use a locally finite triangulation with the discrete locally finite node set among the vertices and boundary a subcomplex. Off the nodes $j_*\Lambda$ is a local system all the way to the boundary. For degree two the sheaf cohomology is the cokernel of the ordinary incidence differential from edge to triangle cochains, with the coefficient transports. Indeed filter by closed skeleta. On each open cell the coefficients are constant and the relative contribution is the compactly supported cohomology of that open cell, concentrated in its dimension. For infinitely many cells take products since the cells form a locally finite family of closures and cohomology here uses unrestricted supports. The differential between edges and triangles is ordinary signed transport by excision near an edge interior. Thus the modified vertex stalks are irrelevant to this top cokernel.

Each edge-to-triangle transport is an isomorphism. In the dual graph choose a spanning tree. If finite with boundary, root at a triangle with boundary edge and solve arbitrary prescribed triangle values by working inwards from the leaves, finally using the boundary edge. If infinite, root anywhere. For each finite descendant subtree solve toward its parent first. On the remaining tree each vertex has an infinite child by local finiteness. Starting at the root solve the equation at each vertex using one such child edge, assigning zero on other still unassigned child edges. This defines unrestricted cochains and solves every equation. Non-tree edges can be set to zero. The same proof applies to constant real coefficients. This proves both vanishings for the claimed surfaces.

## 5. Limits of base determination

Even without singularities take $B=\mathbb R^3\setminus\{0\}$ and $B\times T^3$ with forms $\sum dI_i\wedge d\theta_i$ and the same form plus the pullback of an area form under radial projection to $S^2$. Both have the same action lattice, compact connected fibers and commuting global integrals $I_i$. The first form is exact, the second integrates nontrivially over a sphere at fixed angles. They cannot be symplectomorphic. Taking a product with a standard elliptic plane adds singular fibers and leaves the same obstruction. Conversely the simple-focus hypothesis controls a genuinely local issue. Tang's multiple-pinch counterexamples have matching singular affine data without a fiberwise symplectomorphism. Forgetting the transverse smooth structure also invalidates the logarithmic comparison in Section 1. The theorem specifies the data and fiber class to which its base-only local test applies.

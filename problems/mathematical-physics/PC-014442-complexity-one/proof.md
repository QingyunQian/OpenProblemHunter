# Reduction of complexity-one symplectic classification to orbit-space data and abelian cohomology (Partial result)

## 0. Scope and status (partial result)

**Status:** **Partial result** toward PC-14442. This note does **not** claim a full solution of PC-14442.

**What is established here (reduction to the reduced orbit space):**
1. *Reduction of global equivariant symplectic equivalence to orbit-space data plus an abelian $\check{H}^1$-torsor (Sections 1–5).* For connected $2n$-dimensional ($n \ge 3$, and also valid for $n \ge 2$) symplectic manifolds carrying an effective Hamiltonian $T = \mathbb{T}^{n-1}$-action with proper momentum map $\Phi : M \to \mathfrak{t}^*$ and a $T$-invariant integrable system $F = (\Phi, f)$ with almost-everywhere independent differentials and Williamson-nondegenerate singularities (allowing hyperbolic blocks, disconnected joint fibers, and both point and surface reductions), global symplectic classification up to $T$-equivariant symplectomorphisms preserving connected Lagrangian leaves (and allowing integral-affine changes on $\mathfrak{t}^*$) is reduced to:
   - the marked reduced orbit-space datum $(X, \mu, \mathcal{P})$ equipped with a compatible quotient atlas of Marle–Guillemin–Sternberg linear slice models (Sections 2–3), taken up to compatible orbit-space isomorphisms; together with
   - an explicitly defined abelian sheaf $\mathcal{A}$ of smooth $T$-valued quotient functions on $X$ satisfying $\sum d\mu_l \wedge da_l = 0$ on the free stratum (Section 4, proved to classify all equivariant symplectomorphisms covering $\mathrm{id}_X$, including across isotropy orbits and disconnected stabilizers), a Čech gluing obstruction $\mathfrak{o}(X) \in \check{H}^2(X, \mathcal{A})$, and, when $\mathfrak{o}(X) = 0$, a point of an $\check{H}^1(X, \mathcal{A})$-torsor acted on affinely by compatible isomorphisms of $(X, \mu, \mathcal{P})$ (Section 5).
2. *Explicit continuous marked-torsor example (Section 6).* An explicit family $\omega_\lambda$ on $T^d \times (\mathbb{R}^d \times T^2)$ with Morse saddle reductions exhibits identical quotient partitions and local tests while having equivalence over the identity marking precisely when $\lambda - \lambda' \in \mathbb{Z}$, showing that the $\check{H}^1(X, \mathcal{A})$-torsor carries nontrivial continuous symplectic moduli even on a free model.

**What remains open (explicitly NOT resolved by this submission):**
1. *No explicit parametrization or decision procedure for equivalence of $(X, \mu, \mathcal{P})$.* The reduced invariant still contains the entire marked orbit space $(X, \mu)$ together with its compatible quotient atlas and leaf partition $\mathcal{P}$, up to all compatible isomorphisms. Nothing in this proof extracts explicit combinatorial, numerical, or finite-dimensional/analytic invariants deciding isomorphism classes of $(X, \mu, \mathcal{P})$. In particular, as discussed in Section 7, decomposing $(X, \mu, \mathcal{P})$ and the $\check{H}^1(X, \mathcal{A})$-torsor into concrete invariants analogous to the 4D semitoric invariants—Vũ Ngọc's semi-global focus-focus Taylor series (`arXiv:math/0208245`), the Pelayo–Vũ Ngọc marked polygon, height, and twisting-index invariants (`arXiv:0806.1946`, `arXiv:0903.3376`; non-simple extension by Palmer–Pelayo–Tang, `arXiv:1909.03501`)—or explicit invariants for hyperbolic singularities and disconnected fibers (cf. Sepe–Tolman `arXiv:2402.05814`, Palmer `arXiv:2510.05337`) remains completely open.
2. *No intrinsic realization (range) criterion on $(X, \mu, \mathcal{P})$ alone.* In Section 2, admissibility of the partition $\mathcal{P}$ on $(X, \mu)$ is defined by the *existence* of compatible lifted smooth quotient functions $u_i$ on the slice models inducing $\mathcal{P}$ as connected components of joint levels and passing the rank and Williamson tests. Because that condition assumes the existence of such functions $u_i$ (largely restating that the local models carry an integrable system of the required kind), **the question of which abstract orbit-space data $(X, \mu, \mathcal{P})$ arise is not resolved beyond this witness-based characterization**. Only the secondary gluing obstruction $\mathfrak{o}(X) \in \check{H}^2(X, \mathcal{A})$ for assembling a global Hamiltonian $T$-manifold over a prescribed compatible witness-admissible atlas is characterized cohomologically.

---

## 1. Form of the reduction

Put $d=n-1$, $T=\mathbb R^d/2\pi\mathbb Z^d$. Use $\iota_{\xi_M}\omega=-d\langle\Phi,\xi\rangle$. The construction below reduces the equivariant symplectic classification problem to data on the stratified orbit space $X = M/T$ of dimension $d+2 = n+1$ together with abelian Čech cohomology. Retaining the reduced orbit space directly permits a uniform reduction covering elliptic, hyperbolic, and focus-focus singularities, disconnected joint levels, and both point and two-dimensional symplectic reductions.

There are three pieces in this reduced description:

1. A **marked orbit space** $(X, \mu)$ over momentum space $\mathfrak{t}^*$, equipped with a compatible quotient atlas of linear slice models and a leaf-component partition $\mathcal P$ satisfying the witness-based admissibility condition of Section 2 and the local chart-liftability tests of Section 3.
2. A secondary **global gluing obstruction** $\mathfrak o(X)=0$ in $\check H^2(X,\mathcal A)$, where the abelian sheaf $\mathcal A$ is determined by $X$ and the momentum coordinates (Section 4).
3. For each witness-admissible compatible orbit space $(X, \mu, \mathcal P)$ with $\mathfrak o(X)=0$, one point of a torsor for $\check H^1(X,\mathcal A)$. The reduced equivalence class is taken modulo all compatible isomorphisms of the marked orbit-space data $(X, \mu, \mathcal P)$, acting **affinely** on these torsors (Section 5).

**Reduction theorem (partial result).** Given the witness-based admissibility condition of Section 2 and the local chart-liftability condition of Section 3, isomorphism classes of triples consisting of a compatible witness-admissible marked orbit space $(X, \mu, \mathcal P)$ with $\mathfrak o(X)=0$ and a point of its $\check H^1(X, \mathcal A)$-torsor—modulo compatible isomorphisms of $(X, \mu, \mathcal P)$ acting affinely on the torsors—are in bijection with complexity-one nondegenerate integrable systems $(M, \omega, T, \Phi, f)$ up to $T$-equivariant symplectomorphisms carrying connected leaves to connected leaves (allowing integral-affine transformations on $\mathfrak t^*$). Moreover, for any specified compatible orbit-space isomorphism $b : (X, \mu, \mathcal P) \to (X', \mu', \mathcal P')$, lifting $b$ to a global equivariant symplectomorphism is equivalent to equality of the two torsor points after affine transport along $b$.

This reduction uses the Hamiltonian slice normal form of Marle and Guillemin–Sternberg and an exact computation of the sheaf $\mathcal A$ of equivariant symplectomorphisms invisible in the orbit space. As emphasized in Section 0 and Section 7, it does **not** parametrize compatible isomorphism classes of $(X, \mu, \mathcal P)$ by explicit invariants and does **not** characterize intrinsically which abstract $(X, \mu, \mathcal P)$ admit witness functions $u_i$.

## 2. Quotient charts, the partition, and witness-based admissibility

Use a connected, nonempty, Hausdorff, locally compact second-countable space $X$, a proper map $\mu:X\to\mathfrak t^*$ and the following marked charts.

Choose a closed subgroup $H\subset T$ of dimension $h$, including possibly a finite component group, and a faithful list of $h+1$ unitary characters of $H$ acting diagonally on $V=\mathbb C^{h+1}$. Here faithful means jointly faithful. Use a splitting of $\mathfrak t^*\to\mathfrak h^*$, denoted $\iota$, and a center $\alpha$. The chart range is open in

$$
 Q=\mathfrak h^\circ\times(V/H),\qquad
 \mu(\nu,[z])=\alpha+\nu+\iota\left(\tfrac12\sum_j |z_j|^2\,d\chi_j\right)
 \tag{1}
$$

where $\mathfrak h^\circ$ is the annihilator and character differentials are real weights. Its stabilizer label is the subgroup fixing $z$. Formula (1) identifies the given $\mu$ in this chart. Use the ordinary quotient smooth functions, meaning those smooth on pullback to $(\nu,z)$.

For clarity the reference calculations use the **fixed linear model**
$Y=T\times_H(V\times\mathfrak h^\circ)$. Its two-form is obtained on $T\times V\times\mathfrak h^\circ$ as

$$
 \sum_j d\mu_j\wedge d\theta_j+\omega_V,
 \qquad \omega_V=\sum_j d\operatorname{Re}z_j\wedge d\operatorname{Im}z_j,
 \tag{2}
$$

descending by $(t,z)\mapsto(t a^{-1},a z)$ for $a\in H$. The two contractions cancel on the infinitesimal diagonal. The remaining regular angle-momentum pairs and the slice form give nondegeneracy on the quotient. This is the Hamiltonian orbit normal form of Marle and Guillemin–Sternberg, written for a torus. The dimension of the slice follows from $2(d+1)-2(d-h)=2(h+1)$. Faithfulness is necessary since an element in the kernel acts trivially on an open set, hence everywhere by an invariant metric and connectedness.

Keep a partition $\mathcal P$ on $X$. We impose the following **witness-based admissibility condition** on $\mathcal P$: there must exist compatible real functions $u_i(\nu,[z])$ on the charts agreeing as functions on overlaps, smooth in the preceding quotient sense, inducing exactly $\mathcal P$ by taking connected components of joint levels of $(\mu,u)$ in $X$, and passing the two local differential tests below in the model (1)–(2):

* The first derivatives of $(\mu,u_i)$ have rank $n$ almost everywhere. Measure zero may be tested in smooth coordinates of (2).
* At a point of rank $r<n$, let $E$ be the span of the Hamiltonian vectors of the components there. On $E^\omega/E$ use the descended Hessians of combinations whose differential vanishes there. Require the corresponding Hamiltonian matrices to span a Williamson Cartan algebra. Equivalently require dimension $n-r$ and some real combination with $2(n-r)$ distinct complex eigenvalues. The matrices commute, so with such an element they span its full Cartan centralizer. The Hessians descend since differentiating commutation at the critical point of a combination makes its Hessian vanish against the component flows.

The functions $u_i$ serve purely as witnesses to admissibility; **their numerical values are discarded when comparing invariants**, so that equivalence depends only on the leaf partition $\mathcal P$ (avoiding an artificial reparametrization requirement on disconnected levels).

**Limitation on realizability (range problem).** Because this admissibility test assumes the existence of lifted smooth functions $u_i$ inducing $\mathcal P$ and passing the rank and Williamson tests, it largely restates on the local models that $(M, F)$ carries a nondegenerate complexity-one integrable system. It does **not** supply an intrinsic criterion on $(X, \mu, \mathcal P)$ alone (without positing the functions $u_i$), so the question of which abstract orbit spaces and partitions $(X, \mu, \mathcal P)$ arise is **not resolved** beyond this witness-based characterization.

## 3. A coordinate test on the orbit-space atlas

Chart changes preserve $\mu$ and stabilizer labels. The same tests apply to isomorphisms of such atlases after transporting $T$ and $\mu$ by one common torus automorphism and the dual inverse affine change with an arbitrary translation. Isomorphisms also carry $\mathcal P$ to $\mathcal P'$.

Here is the additional compatibility test for a quotient map $b:Q_i\supset U\to U'\subset Q_j$. It is local at every quotient point. On the free locus require an ordinary diffeomorphism. In (2) above free points use local bundle sections $s,s'$ with angles $\theta,\theta'$ over the quotient. Denote their respective pulled back forms by $\beta,\beta'$. On this locus (2) is $\sum d\mu_l\wedge d\theta_l+\beta$, because subtraction of the angle term is basic.

Seek functions $a$ into $T$ on these **free quotient** patches satisfying

$$
 \beta-b^*\beta'=\sum_l d\mu_l\wedge da_l .
 \tag{3}
$$

Here $da_l$ is the differential of any local argument. Require the transformation law $a\mapsto a+c-c'\circ b$ on changing the sections to $c\cdot s,c'\cdot s'$. Near a nonfree point the functions must be chosen on the free part of one whole neighborhood. Impose the following ordinary smooth extension test in the known coordinates (2): the expressions

$$
 (\theta,x)\longmapsto (\theta+a(x))\cdot s'(b(x))
 \tag{4}
$$

in model coordinates and their inverses extend smoothly across the missing coordinate loci. For an entirely derivative-based version take local smooth Euclidean charts in $T\times_H(V\times\mathfrak h^\circ)$, e.g. via sections of $T\to T/H$. Around each missing point require images in a relatively compact subchart and continuous limits there of the coordinate expressions of every order, including order zero, on the dense domain. This tests smooth extension. In a source trivialization the missing locus lies in the union of coordinate planes $z_j=0$ because the full-support slice is free. On a small ball any line segment can be translated by arbitrarily small amounts to avoid these real codimension-two planes. Integrate derivatives along those segments and pass to the limit, inductively in the derivative order. This proves the asserted sufficiency. Necessity follows by shrinking charts.

These tests are equivalent to local equivariant symplectic liftability. Every equivariant map on free fibers has (4), and pullback of the form gives exactly (3). The extensions are mutual inverses, equivariant and symplectic by density. This description also explains why checking only the reduced area forms can miss data. On a free contractible product box with coordinates $(\mu,s_1,s_2)$, equality of reduced forms does suffice locally. The closed difference in (3) vanishes on each two-dimensional slice. A primitive can be made zero along slice tangents by subtracting a smoothly parameterized leafwise primitive there. The resulting primitive $\sum b_l\,d\mu_l$ gives $a_l=-b_l$. Across nonfree loci use the specified extension test.

## 4. The abelian coefficient sheaf

On any open $U\subseteq X$, $\mathcal A(U)$ consists of smooth quotient functions $a:U\to T$ satisfying
$\sum d\mu_l\wedge da_l=0$ on the free stratum, with pointwise addition. On free boxes this just says $a$ locally depends only on $\mu$ with a symmetric Jacobian in angular coordinates. Indeed the mixed and pure momentum coefficients give these two conditions. Quotient smoothness agrees in compatible charts by (4).

**Lemma.** On a model, all equivariant symplectic automorphisms over the identity of $U$ are exactly the translations by $\mathcal A(U)$.

One direction and uniqueness follow from (3) and density. We verify smoothness of the translating function at isotropy orbits. Recenter the Hamiltonian model there and use a small product neighborhood of the zero slice. On the full-support set, where all $z_j\ne0$, write $a$ for the unique free translation. It is constant under independent rotations of the $z_j$. Indeed each such path is contained in a connected piece of a momentum fiber and on free boxes $a$ locally depends only on $\mu$.

Apply the automorphism to $[1,z,\nu]$ and write its value $[t'(z,\nu),w(z,\nu),\nu]$ using a local smooth section for $T\to T/H$ near the image of the central orbit. The coset coordinate is the coset of $a$ on full support. Thus $t'$ is invariant under independent rotations there, and by continuity everywhere. On full support $w_j/z_j$ is the $j$th character of the element of $H$ relating $t'$ and $a$, and is likewise rotation invariant. Consequently $w_j$ is equivariant of weight one in its own coordinate and invariant in the others, everywhere by density. Restrict $w_j$ to real diameters. It is odd in the $j$th variable, hence division by that variable is smooth by integration of the first derivative. The result is even in all diameter variables. A smooth even function with parameters is smooth in squared radii up to the faces, by Taylor expansion with remainders to arbitrary order. Rotation equivariance therefore extends $w_j/z_j$ smoothly to the full slice. The tuple of these ratios lies in the closed embedded image of $H$ under its characters by density. Invert that embedding and combine with $t'$ to recover a smooth extension of $a$. It is invariant under the model identifications by uniqueness on the dense set. This proves the lemma, including disconnected stabilizers.

Conjugating a translation by an equivariant local lift transports only its argument on the quotient. There is no twisting by unknown automorphisms of a singular leaf. This is the reason the coefficient sheaf on $X$ suffices for the reduction over a fixed marked orbit space.

## 5. Gluing obstruction, marked torsor, and affine transport

Choose an atlas refined so that overlap comparisons in Section 3 are defined on entire double intersections. This is possible even when the initial tests are germwise. For example start with a locally finite shrinking with closures inside the charts. Near each point only finitely many closures meet it. Choose a neighborhood meeting only those sets and carrying comparisons between every pair of their original charts. Take a common refinement by the shrinking and these neighborhoods, small enough that each refined set lies in one such neighborhood. For a nonempty overlap its two labels therefore admit a comparison on that overlap.

Write $L_{ij}$ for the comparisons from chart $j$ to chart $i$, choosing inverse comparisons in reverse order. Over triple intersections compute

$$
 L_{ij}L_{jk}=\tau_{c_{ijk}}L_{ik},
$$

where $\tau$ denotes translation. The lemma gives $c_{ijk}\in\mathcal A$ and on the free part these are just sums of the angular changes in (4) in consistent sections. Associativity gives $\delta c=0$. Replacing $L_{ij}$ by $\tau_{b_{ij}}L_{ij}$ adds $\delta b$. Refinements restrict these formulas. To compare atlases use their union, since compatibility was required also for cross comparisons. This proves the well-defined obstruction $\mathfrak o(X)=[c]\in\check H^2(X,\mathcal A)$.

If a system exists, its own chart transitions have zero defect. Conversely, when the class vanishes choose after refinement $b$ with $\delta b=-c$. Glue the prescribed model opens by the corrected maps. The cocycle condition ensures that the result is locally the indicated model over every quotient open. Points in different orbits can be separated using the Hausdorff space $X$, points in one orbit within a chart. We may use a countable refinement. This gives a second-countable Hausdorff symplectic manifold with a global Hamiltonian $T$-action, effective on the dense free locus. It is connected since its orbit map is open with connected fibers and the quotient is connected. The orbit projection is proper by compactness of $T$ (or use relatively compact neighborhoods and their compact saturations). Consequently $\Phi$ is proper by properness of $\mu$. The witness scalar functions $u_i$ glue after pullback, are invariant, and satisfy involution, rank, and Williamson nondegeneracy by the Section 2 tests. Joint levels are compact and all component flows complete since they preserve the compact momentum fibers.

The leaves are exactly the inverse images of the parts of $\mathcal P$. Indeed taking the orbit quotient of a compact joint level is a closed surjection with connected fibers. The preimage of each connected component is connected, since a separation would give a separation of its image. Conversely any connected set maps into one component. The quotient topology of the leaf space is the one from $X/\mathcal P$ since quotient maps compose. This also deals with distinct sheets over the same numerical value.

For fixed marked $X$, solutions of $\delta b=-c$ modulo coboundaries and refinements form the claimed $\check H^1(X,\mathcal A)$-torsor. Two corrected families differ by a cocycle and an equivariant identification over $X$ differs from the local identities by translations, exactly a coboundary. Any cocycle gives a realization by the same gluing. This proves completeness over a fixed compatible witness-admissible marking.

For an isomorphism between markings, transport the torus first and use local comparisons $P_i$ lifting the specified quotient map. Given corrected transitions $D_{ij}$ and $D'_{ij}$ on a common cover, compute
$P_iD_{ij}P_j^{-1}(D'_{ij})^{-1}$. This is a translation one-cocycle in target coordinates. Its class is independent of the comparisons and vanishes exactly when they can be corrected to give the required global map. This is the affine transport rule, since changing $D_{ij}$ by a cocycle adds its transported class. A system isomorphism necessarily induces a compatible quotient map preserving the partition, by the orbit normal form and Section 3. Conversely the zero-class comparison gives the desired system isomorphism by the preceding paragraph. This completes the proof of the reduction theorem.

## 6. A check on the global torsor datum

For $X=\mathbb R^d\times T^2$ take $\mu=I$, angular coordinates $s,t$ of period $2\pi$, and $u=\cos s+2\cos t$. On $T^d\times X$ consider

$$
 \omega_\lambda=\sum_{i=1}^d dI_i\wedge d\theta_i+ds\wedge dt+\lambda\,dI_1\wedge ds .
$$

These forms are skew-symmetric and symplectic (with $\omega_\lambda^{d+1}$ independent of $\lambda$, determinant $1$ in standard coordinates), with proper momentum map $\Phi = I$ and a Morse function $u$ with saddle (hyperbolic) critical points on every reduced surface. They have identical quotient spaces, identical partitions $\mathcal P$, and identical local tests. Over the identity marking they are equivalent exactly for $\lambda-\lambda'\in\mathbb Z$. In (3) the $I_1,s$ coefficient requires $\partial_s a_1=\lambda-\lambda'$, and $2\pi$-periodicity of the $S^1$-valued angle $a_1$ along $s$ yields $\lambda-\lambda'\in\mathbb Z$. Conversely this integer times $s$ defines a global angle shear $\theta_1 \mapsto \theta_1 + m s$. Thus even on a free model, the marked $\check H^1(X,\mathcal A)$-torsor carries a nontrivial continuous $\mathbb R/\mathbb Z$ parameter modulo compatible re-markings.

## 7. Relation to explicit semitoric and hyperbolic invariants, and open problems

To make the boundary between the present reduction and a complete classification theorem explicit, it is instructive to compare with the four-dimensional ($n=2$, $T=S^1$) theory and its generalizations:

- **Semitoric systems and focus-focus singularities ($n=2$, no hyperbolic blocks):** In the Pelayo–Vũ Ngọc classification of simple 4D semitoric integrable systems (`arXiv:0806.1946`, `arXiv:0903.3376`, extended to non-simple focus-focus fibers by Palmer–Pelayo–Tang, `arXiv:1909.03501`), global symplectic equivalence is completely captured by five concrete invariants: the number of focus-focus points, the **marked semitoric polygon** (encoding the integral-affine structure and reduced-area geometry), the **height invariant** (symplectic volume below each focus-focus point in its reduced surface), Vũ Ngọc's semi-global **Taylor series invariant** (`arXiv:math/0208245`, encoding the singular action/rotation-time asymptotics around each focus-focus fiber), and the **twisting index** (relating local focus-focus charts to the global polygon / $\check H^1$-gluing data).
- **Hyperbolic singularities and disconnected fibers:** When hyperbolic blocks are permitted (as in 4D hypersemitoric systems and general nondegenerate complexity-one systems), joint fibers can become disconnected—characterized by Sepe and Tolman (`arXiv:2402.05814`) via tall singular points with a hyperbolic block and connected $T$-stabilizer—and the leaf space acquires multi-sheeted branching and Reeb-graph / separatrix gluing structures (surveyed in Palmer, `arXiv:2510.05337`, Section 7.4).
- **Underlying complexity-one $T$-spaces:** Even before adding the extra integral $f$ and its partition $\mathcal P$, the classification of tall complexity-one Hamiltonian $T$-spaces by Karshon and Tolman (`arXiv:math/0202167`, `arXiv:1109.6873`) already extracts concrete invariants (decorated momentum polytopes, genus, Duistermaat–Heckman measures, and painting/gluing data).

In the reduction proved in Sections 1–5:
1. All of the explicit semitoric invariants (polygon, height, focus-focus Taylor series, and twisting index), their hyperbolic/multi-sheeted counterparts, and their higher-dimensional ($n \ge 3$) generalizations remain **implicitly encoded inside** the isomorphism class of the marked orbit-space datum $(X, \mu, \mathcal P)$ together with its $\check H^1(X, \mathcal A)$-torsor. Extracting a concrete, computable set of invariants that decides equivalence of $(X, \mu, \mathcal P)$ and parametrizes the quotient of the $\check H^1(X, \mathcal A)$-torsor by compatible automorphisms remains open.
2. Characterizing intrinsically which abstract triples $(X, \mu, \mathcal P)$ admit witness functions $u_i$ satisfying the rank and Williamson conditions of Section 2 (and which compatible atlases satisfy $\mathfrak o(X) = 0$)—i.e., resolving the full range / realization problem of PC-14442 without assuming the functions $u_i$—likewise remains open.

# An orbit-space classification with an abelian realization obstruction

## 1. Form of the answer

Put $d=n-1$, $T=\mathbb R^d/2\pi\mathbb Z^d$. Use $\iota_{\xi_M}\omega=-d\langle\Phi,\xi\rangle$. The following is a classification by functions on a stratified space of dimension $d+2$ and abelian cohomology. The data can be infinite. They retain the reduced surfaces, which permits a single construction with elliptic, hyperbolic and focus singularities and with disconnected joint levels.

There are three pieces.

1. A **marked orbit space** $X$ over momentum space, with a quotient atlas and a partition $\mathcal P$, as specified in Sections 2–3.
2. An **existence test** $\mathfrak o(X)=0$ in $\check H^2(X,\mathcal A)$, where the abelian sheaf $\mathcal A$ is computed from $X$ and the moment coordinates (Section 4).
3. For each admissible $X$ passing the test, one point of a torsor for $\check H^1(X,\mathcal A)$. The final invariant is taken modulo compatible isomorphisms of the marked orbit spaces, acting **affinely** on these torsors. Section 5 gives the action, including how to compare different choices of origins.

**Classification theorem.** These data, with the local tests below, are necessary and sufficient. Their isomorphism classes are in bijection with the systems in the question up to equivariant symplectomorphisms carrying leaves to leaves, allowing integral-affine changes on momentum space. For any specified compatible quotient isomorphism there is also a test for lifting that very map, given by equality of the two torsor points after transport.

This form of the answer uses the standard Hamiltonian slice theorem and a calculation of the transformations invisible in the orbit space. No symplectic manifold, neighborhood of a whole singular leaf or unknown group of leaf-preserving symplectomorphisms is required as input. The only transition unknowns in the tests are torus-valued functions on the free part of the quotient.

## 2. Quotient charts, the partition and its realizability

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

Keep a partition $\mathcal P$ on $X$. Its admissibility test is a scalar-function certificate. There must exist compatible real functions $u_i(\nu,[z])$ on the charts agreeing as functions on overlaps, smooth in the preceding quotient sense, inducing exactly $\mathcal P$ by taking connected components of joint levels of $(\mu,u)$ in $X$. These functions are witnesses to admissibility. **Discard their numerical values in comparing invariants.** This avoids imposing an unintended reparametrization requirement on disconnected levels.

The following tests on each such representative are imposed using (1)–(2). They involve only derivatives in the specified model.

* The first derivatives of $(\mu,u_i)$ have rank $n$ almost everywhere. Measure zero may be tested in smooth coordinates of (2).
* At a point of rank $r<n$, let $E$ be the span of the Hamiltonian vectors of the components there. On $E^\omega/E$ use the descended Hessians of combinations whose differential vanishes there. Require the corresponding Hamiltonian matrices to span a Williamson Cartan algebra. Equivalently require dimension $n-r$ and some real combination with $2(n-r)$ distinct complex eigenvalues. The matrices commute, so with such an element they span its full Cartan centralizer. The Hessians descend since differentiating commutation at the critical point of a combination makes its Hessian vanish against the component flows.

Thus the certificate tests are linear-algebraic on jets, along with agreement of functions and the level-component test. In particular they require no choices of return maps across hyperbolic separatrices. Equivalently the data can be presented with the scalar functions supplied, quotienting by the partition equivalence just specified.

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

Conjugating a translation by an equivariant local lift transports only its argument on the quotient. There is no twisting by unknown automorphisms of a singular leaf. This is the reason the coefficient sheaf on $X$ suffices.

## 5. Realization, classification and transport

Choose an atlas refined so that overlap comparisons in Section 3 are defined on entire double intersections. This is possible even when the initial tests are germwise. For example start with a locally finite shrinking with closures inside the charts. Near each point only finitely many closures meet it. Choose a neighborhood meeting only those sets and carrying comparisons between every pair of their original charts. Take a common refinement by the shrinking and these neighborhoods, small enough that each refined set lies in one such neighborhood. For a nonempty overlap its two labels therefore admit a comparison on that overlap.

Write $L_{ij}$ for the comparisons from chart $j$ to chart $i$, choosing inverse comparisons in reverse order. Over triple intersections compute

$$
 L_{ij}L_{jk}=\tau_{c_{ijk}}L_{ik},
$$

where $\tau$ denotes translation. The lemma gives $c_{ijk}\in\mathcal A$ and on the free part these are just sums of the angular changes in (4) in consistent sections. Associativity gives $\delta c=0$. Replacing $L_{ij}$ by $\tau_{b_{ij}}L_{ij}$ adds $\delta b$. Refinements restrict these formulas. To compare atlases use their union, since compatibility was required also for cross comparisons. This proves the well-defined obstruction $\mathfrak o(X)=[c]$.

If a system exists, its own chart transitions have zero defect. Conversely, when the class vanishes choose after refinement $b$ with $\delta b=-c$. Glue the prescribed model opens by the corrected maps. The cocycle condition ensures that the result is locally the indicated model over every quotient open. Points in different orbits can be separated using the Hausdorff space $X$, points in one orbit within a chart. We may use a countable refinement. This gives a second-countable Hausdorff symplectic manifold with a global Hamiltonian $T$-action, effective on the dense free locus. It is connected since its orbit map is open with connected fibers and the quotient is connected. The orbit projection is proper by compactness of $T$ (or use relatively compact neighborhoods and their compact saturations). Consequently $\Phi$ is proper by properness of $\mu$. The scalar functions glue after pullback, are invariant, and satisfy involution, rank and nondegeneracy by the tests. Joint levels are compact and all component flows complete since they preserve the compact momentum fibers.

The leaves are exactly the inverse images of the parts of $\mathcal P$. Indeed taking the orbit quotient of a compact joint level is a closed surjection with connected fibers. The preimage of each connected component is connected, since a separation would give a separation of its image. Conversely any connected set maps into one component. The quotient topology of the leaf space is the one from $X/\mathcal P$ since quotient maps compose. This also deals with distinct sheets over the same numerical value.

For fixed marked $X$, solutions of $\delta b=-c$ modulo coboundaries and refinements form the claimed torsor. Two corrected families differ by a cocycle and an equivariant identification over $X$ differs from the local identities by translations, exactly a coboundary. Any cocycle gives a realization by the same gluing. This proves completeness over a marking.

For an isomorphism between markings, transport the torus first and use local comparisons $P_i$ lifting the specified quotient map. Given corrected transitions $D_{ij}$ and $D'_{ij}$ on a common cover, compute
$P_iD_{ij}P_j^{-1}(D'_{ij})^{-1}$. This is a translation one-cocycle in target coordinates. Its class is independent of the comparisons and vanishes exactly when they can be corrected to give the required global map. This is the affine transport rule, since changing $D_{ij}$ by a cocycle adds its transported class. A system isomorphism necessarily induces a compatible quotient map preserving the partition, by the orbit normal form and Section 3. Conversely the zero-class comparison gives the desired system isomorphism by the preceding paragraph. This concludes the classification.

## 6. A check on the global datum

For $X=\mathbb R^d\times T^2$ take $\mu=I$, angular coordinates $s,t$ of period $2\pi$, and $u=\cos s+2\cos t$. On $T^d\times X$ consider

$$
 \omega_\lambda=\sum dI_i\wedge d\theta_i+ds\wedge dt+\lambda\,dI_1\wedge ds .
$$

These are symplectic with proper momentum and a Morse function on every reduction, including saddle points. They have identical quotient partitions and local tests. Over the identity marking they are equivalent exactly for $\lambda-\lambda'\in\mathbb Z$. In (3) the $I_1,s$ coefficient requires $\partial_s a_1=\lambda-\lambda'$ and its integral gives the integer constraint. Conversely this integer times $s$ defines a global angle. Thus even a free model can require the affine transport and cohomology part of the test. This example is explicitly for a prescribed marking.

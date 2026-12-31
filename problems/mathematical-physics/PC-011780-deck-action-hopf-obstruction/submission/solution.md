# PC-11780 · A mapping-cone obstruction to finitely many prime geodesics without global monodromy invariants

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Generic infinitude of closed geodesics with infinite nonabelian fundamental group](https://openrsi.foundation/openrsi-physics/commons/p/PC-011780/)

**Partial result**

Under the stated homology hypotheses, generic infinitude holds. This includes one-ended universal covers in dimension four with nonzero second homology over some prime field. If one element has pairwise nonconjugate positive powers, the conclusion holds for every bumpy metric in the class.

No finite generation in the first nonzero degree or invariant or coinvariant under the whole group is assumed. The aspherical case and the unrestricted conjecture remain open.

## A criterion using the universal cover

Let $X=\widetilde M$, with $M$ as in PC-11780. Suppose for some $m\ge2$ and prime $p$,
$$
 X \text{ is }(m-1)\text{-connected},\qquad
 H_m(X;\mathbb F_p)\ne0,\qquad
 \dim_{\mathbb F_p} H_i(X;\mathbb F_p)<\infty\quad(i=2m-1,2m).
 \tag{1}
$$
Then the generic infinitude in the question holds. **No finite generation of $H_m(X)$, or hypothesis on the action of the fundamental group, is needed.** More precisely, if some element has pairwise nonconjugate positive powers, every bumpy metric has infinitely many prime geodesic images under (1).

For example this applies for $m=2$ to **any one-ended universal cover of a closed four-manifold with nonzero second homology modulo some prime**. Indeed $H_4=0$ for the open connected cover and $H_3\simeq H_c^1=0$ by orientability, duality and one-endedness. For the last equality use the exact sequence of $(X,X\setminus K)$ and exhaust by compacta with connected complement, absorbing bounded components. More generally the two finiteness conditions are automatic for $\dim M<2m$ since $X$ is noncompact. If $\dim M=2m$ one end suffices by the same argument.

Shelukhin–Zhang [1, Theorem A and Corollary 3] use an invariant or coinvariant of the **whole** fundamental group. We use one deck transformation at a time. The main extra step is that even if it and all its powers have no invariant or coinvariant on the first nonzero homotopy group, a cup-product construction on mapping cones forces one in a different degree. The use of a finite field is important even though the loop-space exact sequence uses integral homotopy.

## 1. A necessary condition from the energy filtration

Let $g\in\pi_1(M)$ have pairwise nonconjugate positive powers. If a bumpy metric has only finitely many prime closed geodesic images, then
$$
 1-g^s:\pi_j(X)\longrightarrow\pi_j(X)
 \quad\text{is an automorphism for all }j\ge2,\ s\ge1.
 \tag{2}
$$
Here and below we use the canonical change of base point in a simply connected space. Taking the inverse generator makes no difference to (2).

To see this, adapt [1, §3] as follows. For fixed $j$, only finitely many iterated critical circles on the free loop space have Morse index in $[1,j+1]$. Indeed each prime of positive mean index eventually exceeds this range and a prime of zero mean index has index zero on every iterate, by the index properties recalled in [1]. There are only two orientations per prime image. In justification, two unit-speed periodic geodesics with the same image have a common subarc by covering one with finitely many embedded closed arcs and applying the finite closed cover property on a small interval of the other. Uniqueness of the geodesic equation then identifies them up to shift and reversal.

For all sufficiently large $s$ the component with monodromy $g^s$ therefore has no critical circle in this positive index range. There are no constant loops in it. Bumpiness makes each index-zero critical circle a strict Morse–Bott minimum transversely. There is precisely one such circle since handles of index at least $j+2$ cannot join components. The inclusion of this circle induces isomorphisms on homotopy through degree $j$. Indeed the negative disk bundle of a circle of index $k$ attaches relative cells in dimensions $k,k+1$, independently of twisting. The usual sublevel filtration and deformation lemma apply as in [1]. A compact family of loops or homotopies has bounded energy, so no step at infinity is required.

Evaluation on this circle injects its fundamental group into $\pi_1(M)$ since a full turn of the parametrization evaluates to an infinite-order element (possibly a power of the prime loop). Thus the kernel of evaluation on $\pi_1$ vanishes, and the component has trivial homotopy in degrees $2,\ldots,j$. By [1, Proposition 13] the two adjacent arrows in the evaluation exact sequence now imply that $1-g^s$ on $\pi_j(X)=\pi_j(M)$ is bijective. For $j=2$ it is the vanishing **kernel** at $\pi_1$ that gives surjectivity.

This gives bijectivity for all sufficiently large $s$, with a threshold depending on $j$. For arbitrary $s$ take a large multiple $sk$ and factor $1-g^{sk}=(1-g^s)(1+g^s+\cdots+g^{s(k-1)})$. The factors commute, hence each is bijective. This proves (2).

## 2. A pairing which detects the missing coinvariant

Write $k=\mathbb F_p$, $A=H_m(X;k)$, and let $T$ denote the action of $g$. By Hurewicz and universal coefficients $A=\pi_m(X)/p\pi_m(X)$. Thus (2) implies that $1-T^s$ is bijective on $A$ for every $s\ge1$, since an automorphism of the integral group and its inverse preserve its multiples of $p$. **Every nonzero Laurent polynomial over $k$ acts invertibly on $A$** with the variable acting as $T$. After removing a monomial it divides $1-t^s$ for some $s$: all its roots live in finite extensions and are roots of unity, and multiplying $s$ by enough powers of $p$ accounts for multiplicities. Consequently $A$ is a vector space over $K=k(t)$.

Choose $a\ne0$ in $A$ and a $K$-linear functional $\ell:A\to K$ sending $a$ to $1$. Write $\bar z$ for the involution $t\mapsto t^{-1}$ of $K$. For any $k$-linear $\lambda:K\to k$,
$$
 B_\lambda(v,w)=\lambda\big(\ell(v)\overline{\ell(w)}\big)
$$
is bilinear over $k$ and invariant when $T$ acts on both inputs.

Let $u\in H^m(X;A)$ correspond to the identity of $A$, using field coefficients. Choose $\lambda$ to annihilate all evaluations of the $K$-valued class
$$
 (\ell\otimes\bar\ell)_*(u\smile u)\in H^{2m}(X;K),
$$
where the coefficient map includes multiplication in $K$. These evaluations span only a finite-dimensional $k$-space by (1). We can at the same time choose some $s\ge1$ with
$$
 \lambda(t^{-s}+(-1)^m t^s)\ne0.                                      \tag{3}
$$
Indeed the displayed Laurent polynomials for positive $s$ are linearly independent even in characteristic two. Extend a functional from the finite span and one independent vector to $K$. We have obtained
$(B_\lambda)_*(u\smile u)=0$ in $H^{2m}(X;k)$.

Moreover **every** $\alpha\in\pi_{2m-1}(X)$ has zero mod-$p$ Hurewicz image. On the finite-dimensional target $H_{2m-1}(X;k)$ the automorphism $T$ has finite order, say $r$. Write $\alpha=(1-g^r)\beta$ using (2) and apply naturality. This is why the two upper-degree hypotheses in (1) are separate.

## 3. The secondary invariant

For $\alpha:S^{2m-1}\to X$ attach an oriented $2m$-cell along $\alpha$ and write $X_\alpha$ for the resulting space. The class $u$ has a unique extension $u_\alpha$ in degree $m$ since $m\ge2$. Let $\sigma_\alpha$ be the absolute image of the relative top cell cohomology generator with coefficients in $k$. This image is nonzero: the preceding connecting map evaluates on the attaching sphere, which is zero in mod-$p$ homology by §2. Exactness and the previously arranged vanishing on $X$ now define a unique scalar
$$
 (B_\lambda)_*(u_\alpha\smile u_\alpha)=H(\alpha)\sigma_\alpha .
$$
This is the mapping-cone definition of a Hopf pairing, with coefficients chosen for the deck action. It is homotopy invariant by the map of cones for homotopic attaching maps, and $H(g\alpha)=H(\alpha)$ by the map extending $g$ by the identity on the attached cell. The latter pulls back the tautological class with coefficient action $T$, which cancels in $B_\lambda$.

For additivity attach the cells for $\alpha,\beta$ simultaneously. Their two relative generators still inject in absolute cohomology, and restriction to each one-cell extension shows that the resulting class has coordinates $H(\alpha),H(\beta)$. The pinch defining $\alpha+\beta$ gives a map from its cone to this two-cell extension, identity on $X$ and of relative degrees $(1,1)$. Pullback adds the coordinates. Thus $H:\pi_{2m-1}(X)\to k$ is a homomorphism.

Represent $a$ and $T^s a$ by maps of $m$-spheres using integral Hurewicz followed by reduction. Map their wedge into $X$, and take $\alpha$ to be the image of the attaching map of the top cell of $S^m\times S^m$ (the Whitehead product up to sign [2]). This extends to a map from the product to $X_\alpha$ of relative degree one. The pullback of $u_\alpha$ is $a x+T^s a\, y$ in the two standard sphere generators. Evaluation on the product gives
$$
 H(\alpha)=B_\lambda(a,T^s a)+(-1)^m B_\lambda(T^s a,a)
 =\lambda(t^{-s}+(-1)^m t^s)\ne0
$$
up to the orientation convention. Since $H$ is invariant, it kills the image of $1-g$. This contradicts (2) in degree $2m-1$, completing the bumpy case.

## 4. Genericity and limits of the argument

If positive powers of a nontrivial element repeat up to conjugacy, the Ballmann–Thorbergsson–Ziller alternative applies as in [1, proof of Corollary 3]. Otherwise choose any nontrivial $g$ and use §§1–3. In the latter branch take the open sets of smooth metrics with at least $j$ nondegenerate prime images for each $j$. Nondegenerate periodic orbits continue, and finitely many distinct compact images remain distinct under a small perturbation. Each open set contains every smooth bumpy metric under (1). Smooth bumpy metrics are $C^\infty$ dense by the bumpy metric theorem, hence this intersection is dense also in the $C^4$ topology. In the repeating-powers branch use the smooth-metric argument of [1, Remark 7], which treats that branch separately. Thus the conclusion is a dense countable intersection, without requiring the smooth metrics with their weaker topology to be a Baire space.

The obstruction concerns the deck module in degree $m$ and a secondary invariant in degree $2m-1$. It places no restriction of this form on aspherical manifolds and does not address all covers with homology in the upper two degrees of (1).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011780/)

1. [Shelukhin and Zhang, Remark on non-contractible closed geodesics and homotopy groups](https://arxiv.org/pdf/2307.13877), Proposition 13, §3, proof of Corollary 3 and Remark 7, including their use of the repeating-powers case of Ballmann–Thorbergsson–Ziller.
2. [Hatcher, Algebraic Topology](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf), Whitehead products and mapping-cone Hopf invariants. The deck-invariant coefficient construction is given here.
3. [Contreras and Mazzucchelli, Closed geodesics and the first Betti number](https://arxiv.org/abs/2407.02995), for the broader question.

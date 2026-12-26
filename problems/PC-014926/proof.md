# Can a three-leg sigma count carry the degree-two anomaly?

## The vertex problem

Let $S$ be the simple string labels, with faithful grades $p(a)\in G$, unit, duals, and at least one fusion output for each pair. Let $s(a)\in\mathbb F_2$ mark a proposed endpoint type. For a normalized cocycle $n$, the candidate rule at every supported vertex is
$$
 s(a)+s(b)+s(c)=n(p(a),p(b))\quad (N_{ab}^c>0). \tag{1}
$$
One must distinguish a microscopic marker from a label defined by imposing conservation itself. See [Zhou and Gu, Definition II.3 and the conjecture at Eq. 176](https://arxiv.org/abs/2410.19126). If the marker is a function only of the grade, the right hand side is its coboundary. The following tests remain when that assumption is dropped.

## Exact lift criterion, including the cost in labels

Form the group $U$ with one generator $[a]$ per simple and relations $[a][b]=[c]$ for all supported channels. This is the group universal for gradings of the fusion support. Write $p:U\to G$ also for the induced epimorphism. Then

1. Some marking satisfies (1) iff $p^*[n]=0$ in $H^2(U,\mathbb F_2)$.
2. For a nonzero class every solution induces a **surjective** grading by the central extension $\widehat G_n$ and every sector must contain both marked and unmarked labels. In particular $|S|\ge 2|G|$.
3. For ordinary fusion categories, each of these two halves has exactly half the sector's squared Frobenius–Perron dimension. This last statement uses ordinary fusion dimensions, without any convention for dividing out Clifford endomorphisms in a supercategory.

Indeed the multiplication on the extension is $(t,g)(u,h)=(t+u+n(g,h),gh)$. The assignments $[a]\mapsto(s(a),p(a))$ respect the presentation exactly when (1) holds. Splitting the extension pulled back to $U$ is exactly the existence of such a homomorphism over $G$. All solutions for fixed $n$ differ by characters of $U$. Shifting $n$ by a coboundary shifts the marking by the associated grade function.

The image surjects to $G$. If it missed the nontrivial kernel element, projection would be an isomorphism on the image, splitting the extension. Every element in the image occurs on an actual label, by taking duals for inverses and successive fusion outputs for products. Thus even the **neutral sector** must carry a nontrivial parity grading. For the dimension assertion, let $R_x$ be the sum of labels in extension grade $x$ weighted by their FP dimensions. For simple $a$ in grade $y$, reciprocity gives $aR_x=d_aR_{yx}$, since all contributing inputs to any output in $yx$ must lie in $x$. Taking dimensions proves equality of the squared weights of all extension grades.

There is a further orientation check. Equation (1) implies $s(a^*)+s(a)=n(g,g^{-1})$. A duality-invariant marker requires a representative vanishing on all such pairs. For involutions $g$ the value $n(g,g)$ is invariant under normalized rephasings. A class restricting nontrivially to any order-two subgroup is therefore impossible with such a marker.

## A dimension obstruction beyond grade dependence

Suppose dimensions obey a positive fusion rule $d_ad_b=\sum_c r_{ab}^c d_c$ with positive **rational** coefficients on the support, and $d_a\in(\sqrt2)^{s(a)}\mathbb Q_{>0}$. This includes the elementary Ising dimension pattern and rational multiplicity adjustments. Then every supported vertex has **even** marked parity. The product has only one of the two rational components in $\mathbb Q(\sqrt2)$; positivity prevents cancellation of the other component on the right. Hence (1) forces $n=0$ pointwise. Adding more labels of the same two dimension types cannot repair the conjecture. This argument does not assume every q-type object has Ising dimension.

## An explicit nonzero test and the missing bulk datum

Take $G=\mathbb Z_4^2$ and $n(g,h)=g_1 h_2\bmod 2$ as in [the symmetry-extension example, Eq. 157](https://arxiv.org/abs/2412.18528). Its antisymmetrization is nonzero on the generators, while any coboundary is symmetric on this abelian group. The pointed fusion rules of the 32-element extension, with $s(t,g)=t$, attain the label bound and obey (1). They pass the dual test since $n(g,-g)$ need not vanish generally but can be removed on inverse pairs of order four by a grade redefinition, and vanishes on involutions. In the original section $s$ itself need not be dual invariant. Every object has dimension one, so this is a **grading example only**. Calling those marked invertibles physical Ising strings would violate the intended interpretation.

For an actual Majorana endpoint model, one alternative is to include a bulk leg $b(g,h)$ in addition to an ordinary conserved or grade-shifted marker. Pairing an even total number of endpoint Majoranas locally requires
$$
 s(a)+s(b)+s(c)+b_{\rm bulk}(g,h)+v(g,h)=0
$$
where $v$ records an extra vertex Majorana modulo two, assuming all other local modes occur in pairs. With grade-only markers this gives $[v]=[b_{\rm bulk}]$. Regrouping three inputs gives precisely the cocycle test on the bulk marks from comparing the two parenthesizations. This is a parity constraint only. It does not determine phases or guarantee the super-pentagon. The lift test solves the bare vertex equation and rules out a class of proposed realizations. A physical string-net construction and commuting projectors remain open.

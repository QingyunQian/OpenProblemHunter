# PC-91536 · No elastic limit of the figure-eight knot lies on a sphere or plane

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must every elastic limit of a prime knot lie on a sphere or a plane?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091536/)

**Full solution**

The answer is no. In the prime class $4_1$ every limit in the question is neither spherical nor planar. More generally this holds for every non-torus twist knot. The new step is a quantization theorem for ambient-stationary spherical curves with at most two visits per point. Their normalized bending energy is $(2\pi m)^2$ for a positive integer $m$. In these classes the energy lies strictly between the values for $m=2$ and $m=3$.

I use the energy comparison and nonplanarity from Miura and the strong compactness theorem of Reiter and von der Mosel. The proof treats actual limits of global penalized minimizers. It does not assume isolated contacts or determine the spatial shape.

## 1. Energy and multiplicity of the limits selected by minimization

Write $\mathcal E=L\int|\kappa|^2\,ds$ for normalized bending energy and $e_K$ for its infimum on embeddings of type $K$. It equals the infimum of bending energy at length one. Take the figure-eight knot $4_1$, a tame prime non-torus twist knot [2,5]. The same argument will work for all non-torus twist knots.

There are minimizers in the question and subsequential limits after translations [1,2]. Fix **any** such limit $u$. For a smooth unit-length competitor $v$ of type $K$, the bending energy of the minimizing embedding lies between $e_K$ and $\mathcal E(v)+\varepsilon/\Delta(v)$. Smooth competitors have positive thickness and give the same infimum by approximation. Thus the bending energies tend to $e_K$, as in [2, Theorem B.2]. Normalize the translations at parameter zero. By [3, Theorem 1.1] the convergence to the specified limit is strong in $H^2$ (apply compactness to subsequences and use the $C^1$ limit). In particular $u$ is a closed unit-speed immersion with $\mathcal E(u)=e_K$. This step accounts for possible contact in the limit.

For any compactly supported smooth ambient field $V$, the maps $\mathrm{Id}+tV$ are ambient isotopies for small $|t|$. Apply them to the approximating embeddings. After rescaling and reparametrization these are competitors for $e_K$. Strong convergence and continuity of normalized energy on regular $H^2$ curves give $\mathcal E(u+t V(u))\ge e_K$. Consequently the first variation against every such field vanishes.

The strict energy window needed below is
$$
 4\pi < \sqrt{e_K} < \sqrt{C_{\rm TH}}
 <159/10 < 3\sqrt{\varpi^*},\qquad 159/10 < 6\pi . \tag{1}
$$
Indeed the lower bound follows from the total curvature bound for nontrivial knots, Cauchy–Schwarz and the equality characterization [1, Theorem 6.3]. The upper comparison uses the smooth competitor in [2, Theorem 1.4]. The last part of Appendix A in [2] bounds the square roots of the two component energies by $1213/200$ and $1967/200$ strictly from above, and $\sqrt{\varpi^*}$ by $53/10$ strictly from below. Their energy convention has $C_{\rm TH}$ equal to the square of the sum of the first two square roots. The normalization of $\varpi^*$ agrees with [4] by [2, (A.2)]. If three parameters had one image, [4, Theorem 1.1] would give $\mathcal E(u)\ge9\varpi^*$. Thus each point has at most two visits. The planar possibility is excluded by [2, Theorem 1.3] and (1).

## 2. A spherical quantization lemma

We prove the following statement. A closed unit-speed $H^2$ curve of length one in a round sphere, stationary for $\mathcal E$ under smooth ambient variations in space and having at most two visits at each point, satisfies
$$
 \sqrt{\mathcal E}=2\pi m,\qquad m\in\{1,2,\ldots\}.
$$
The related planar structure theorem [3, Theorem 12.1] assumes constant curvature magnitude. In space stationarity and the spherical constraint together will give precisely that magnitude. We give the subsequent contact argument on the sphere explicitly.

Translate the sphere center to zero, let its radius be $R$, and denote the curve by $X$, its tangent by $T$, its curvature vector by $K_0=X''$ and its normalized energy by $E$. Primes on restricted fields denote arclength derivatives. For $v=V(X)$ the first variation is
$$
 0=\int\big[2 K_0\cdot v''+(E-3|K_0|^2)T\cdot v'\big]\,ds. \tag{2}
$$
Indeed for general parameter the bending integrand is $|P_{\dot X^\perp}\ddot X|^2/|\dot X|^3$. At unit speed the derivative of the orthogonal projection contributes zero to the squared norm, while differentiation of the denominator and length gives the other two terms. The formula follows also for $H^2$ immersions by smooth approximation.

Use $V(x)=f(x)x$ with smooth compactly supported scalar $f$. Since $X\cdot T=0$ and $X\cdot K_0=-1$, the integrand reduces to
$$
 (E-|K_0|^2) f(X)-2(f(X))''.
$$
The second term integrates to zero. Hence the pushforward by $X$ of $(E-|K_0|^2)ds$ vanishes.

There is no cancellation of different curvature magnitudes between coincident sheets almost everywhere. To see this, cover the parameter circle by finitely many embedded graph arcs. Transverse pairs are isolated in pairs of parameters and thus countable. For tangent pairs use countably many common graph charts over a directed line with nonzero projection of both tangents. Graph functions are locally $H^2$ by the one-dimensional change of variable with speed bounded away from zero. On their equality set their first and second derivatives agree almost everywhere. Apply the fact that an absolutely continuous function has derivative zero almost everywhere on a level set, first to the difference and then to its derivative. Curvature is independent of the direction of traversal. The arclength area formula, or simply summation on graph arcs, now gives $|K_0|^2=E$ almost everywhere on the parameter circle. Write $c=\sqrt E>0$. The curve is $C^{1,1}$.

## 3. Free arcs, crossings and interval contacts

On an isolated arc, including a bundle of two coincident arcs with constant multiplicity, (2) reduces, after division by multiplicity, to
$$
 \int(K_0\cdot v''-c^2 T\cdot v')\,ds=0. \tag{3}
$$
Here both orientations give the same integral. For clarity, ambient variations give all the tests needed for the local regularity argument. Choose a graph coordinate $x=e\cdot X$ with $a=e\cdot T>0$, reversing orientation if needed, and use $v=\eta(x)$ for smooth compactly supported vector functions on the chart, with an ambient cutoff equal to one near the tested part. In this coordinate (3) reads
$$
 \int \left[a K_0\cdot\eta_{xx}
 +\left(\frac{e\cdot K_0}{a}K_0-c^2 T\right)\cdot\eta_x\right]\,dx=0 .
$$
Thus the distributional derivative of $aK_0$ is the bounded vector in parentheses plus a constant. In particular $K_0$ has a continuous representative. On a sphere at position $X$ with tangent $T$, its only choices are
$$
 -X/R^2 \ \pm\ \sqrt{c^2-R^{-2}}\,(X/R)\times T. \tag{4}
$$
The two choices coincide when $cR=1$. Otherwise the sign is locally constant. Differentiation gives $K_0'=-c^2 T$ (for signed coefficient $h$ in (4), the derivative of $(X/R)\times T$ is $-hT$). Hence $X+K_0/c^2$ is fixed, and the arc is part of a circle of radius $1/c$.

For a circular piece the entire contribution to (2) is the endpoint difference of $2 K_0\cdot v'$, since $K_0'+c^2T=0$. At an isolated double point the adjacent arcs are free. Orient each passage continuously across the point. With $T_i$ the tangents and $K_i^-,K_i^+$ the one-sided curvature vectors in those orientations, stationarity implies
$$
 \sum_{i=1}^2 (K_i^--K_i^+)\cdot M T_i=0 \quad\text{for all real matrices } M. \tag{5}
$$
Indeed $DV$ there is arbitrary. At a transverse intersection $M T_1,M T_2$ can be prescribed separately, so both circular pieces continue unchanged on each passage. At a tangency orient both passages in the same graph direction. Then the sum of the two curvature vectors is preserved, so (4) preserves their **multiset**. This endpoint calculation also applies when one side is a coincident bundle and the other side consists of circular pieces. One integrates up to the point on each half of each visit, counting the coincident arc twice.

We still have to justify that more complicated tangential contact sets cannot obstruct the calculation. Near a tangent double point, compactness of the parameter circle and the visit bound give just two local graphs over an interval $I$, with no other strands. Use the same increasing coordinate for both, and write $H\subset I$ for the relatively closed set where their values **and first derivatives** agree. On every component of $I\setminus H$ each graph follows one fixed circle. Indeed at every point in that component the arcs are free or cross transversely. A transverse meeting is locally isolated by the differing slopes, so the continuation just proved applies. The circles are locally fixed and therefore fixed on the component.

No such component can have both endpoints in $H$. At the first endpoint the two continuing circles have a common point and tangent line. If identical, the graphs agree locally by the graph condition, contradicting separation from $H$. If distinct, they cannot have another common point. Their planes both contain the tangent line and are different, since a plane cuts the given sphere in at most one circle. Thus the planes intersect in that line, which meets the sphere only at the tangency. The other graph endpoint would give a different common point.

It follows that $H$ is an interval, possibly a singleton. In its interior there is a coincident circular bundle by (3). Such an interval of positive length cannot have an endpoint inside $I$ abutting a complementary interval. At such an endpoint (5) gives the same curvature choice on both departing sheets as on the repeated arc. The position, tangent line and curvature determine the circle, so the graphs would continue together. We have proved local coincidence throughout the chart or a single isolated tangency. This argument permits arbitrary closed initial contact sets.

## 4. Closing the circles and applying the lemma

There are only finitely many isolated meetings. Otherwise a sequence of them would have limiting visits, distinct by local injectivity. A transverse limit is isolated, and a tangent limit has one of the two neighborhoods just described, both impossible. Cut at the finitely many isolated meetings. Elsewhere continuing along the parameter follows a fixed circle, including through local overlaps. At each cut, (5) gives a matching of incoming and outgoing graph germs of the same circle, with the two halves on opposite sides in graph coordinate. Pair those ends regardless of the original material ordering. In the resulting finite collection of closed traversals each arc is used once with its original multiplicity, the tangent is continuous along each traversal, and no turn reverses direction on its circle. Each traversal therefore has length a positive integer times $2\pi/c$. If there are no cuts the same conclusion holds directly. Total length one proves the quantization lemma.

Apply the lemma to the global limit $u$ if it lay on a round sphere. By (1) the integer $m$ would satisfy $2<m<3$, a contradiction. Thus **every** such limit for $4_1$ fails both alternatives. There is no need to identify which particular spatial minimizer is selected.

## Verification scope

The algebra check tests (2) with the radial field, the endpoint force cancellation, the contact multiplicities and the comparison of rational bounds. It does not simulate the limiting knot. The existence, energy comparison, strong compactness and multiplicity inputs are the cited mathematical results, in particular the recent preprints [2,3].

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091536/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15271)

[1] H. Gerlach, P. Reiter and H. von der Mosel, [The elastic trefoil is the twice covered circle](https://arxiv.org/pdf/1510.06171), Conjecture 1.3, existence and Theorem 6.3.

[2] T. Miura, [The elastic figure-eight knot is not planar](https://arxiv.org/pdf/2610.32320v2), Theorems 1.2–1.4, Appendix A, Theorem B.2. This is the December revision.

[3] P. Reiter and H. von der Mosel, [Elastic knots: compactness, contact, and variational structure](https://arxiv.org/pdf/2610.26823), Theorem 1.1 and the related planar Theorem 12.1.

[4] T. Miura, [Li–Yau type inequality for curves in any codimension](https://arxiv.org/pdf/2102.06597), Theorem 1.1.

[5] [Figure Eight Knot, MathWorld](https://mathworld.wolfram.com/FigureEightKnot.html), prime knot notation. The twist-knot convention and the class $4_1$ are also described in [2, §1.2].

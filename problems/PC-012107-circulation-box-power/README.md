# PC-12107 | A routing-independent filtration and a planar inclusion theorem

Use the graph of propagators with arbitrary external attachments. Fix generic external momenta and work over their rational function field subject to the kinematics. Write $k_e$ for a routing satisfying the vertex equations. Ignore edges fixed by external momenta. Orient edges once. Let $Z$ be the scalar circulation space, the kernel of the oriented incidence matrix.

## Numerator rule

For **each** nonzero $v\in Z$ impose the polynomial identity bound

$$
\deg_t N((k_e+t v_e u)_e)\ \le\ 2|\operatorname{supp}v|-8,
$$

where $u$ is a generic four-vector. A negative bound forces zero. This is exactly generic inverse-eighth falloff under every one-loop variation obtainable by changing the loop basis. Each moving propagator supplies two powers, and the leading term is nonzero for generic $u$. The test includes directions where a subset of propagators stands still. Testing just one routing, or just a generic element of the whole circulation space, misses these strata.

Here is a finite basis algorithm. In any cycle basis $b_j$, bound degree in each four-vector loop variable separately by $2|\operatorname{supp} b_j|-8$ by taking $v=b_j$. Translation in an arbitrary vector detects the highest homogeneous part, proving finiteness. For every nonempty edge subset $T$ solve for $Z_T$ supported inside $T$. Skip it if some edge of $T$ is identically zero there. Substitute a symbolic linear combination of a basis of $Z_T$, and set the coefficients of all powers above $2|T|-8$ to zero as polynomials in its parameters, loop variables and $u$. These linear equations are necessary by Zariski density of exact support and sufficient by exhausting the supports. Four-dimensional dependencies can be imposed at the outset by using components. Intersect with any required covariant tensor space. This construction is independent of affine changes of loop routing.

A non-loop edge contraction identifies circulation spaces by deleting the edge coordinate. The missing flow is uniquely recovered by conservation at one old endpoint. Multiplication of a daughter numerator by the canceled inverse propagator adds exactly two degrees when the missing edge moves and zero otherwise. Thus membership is equivalent on either side of this contact-term identification. A graph with a cycle shorter than four has zero space. One loop with four propagators gives constants.

## Planar theorem

Suppose a plane integrand is a product of signed powers of squared dual distances. Count a denominator with positive weight and a numerator with negative weight, including nonadjacent numerator pairs. Let each internal dual point have net weight four. For every nonempty set $S$ of internal points require

$$
e(S)\le 2(|S|-1)
$$

for the net weight of pairs inside it. Then the term passes **all** circulation tests. This includes the usual weight-four terms with at worst logarithmic simultaneous generic internal coincidences away from external points. Indeed scaling relative coordinates of $|S|$ points costs $4(|S|-1)$ dimensions against $2e(S)$ powers. The criterion is stated termwise and does not assume absence of a divergence canceled only after summation.

Every circulation is a difference of face potentials, zero on the exterior, by planar cycle duality. External dual points have fixed velocity zero. A subset shifted together has crossing net weight

$$
b(S)=4|S|-2e(S)\ge4.
$$

For arbitrary distinct nonzero velocities partition the moving set $S$ into $S_1,\ldots,S_r$. Every pair with different velocities contributes weight once to

$$
\frac{b(S)+\sum_j b(S_j)}2\ge 2(1+r).
$$

This counts even the negative numerator pairs correctly. For generic $u$ each such pair changes degree by two. This proves the claim, including fine-tuned cancellations of edge velocities. For this weight-four distance class the subset test is also necessary, by translating exactly $S$.

## A strict enlargement

Use two pentagons joined by five spokes and attach one external leg to every outer vertex. The graph has six loops. Every edge is on a square, so contraction produces a triangle. Nevertheless the numerator $(x_{\rm center}-x_{\rm ext})^2$ is allowed. The five side faces have net weight four and the central pentagon now has weight four. For subsets consisting of $k$ sides alone the number of internal edges is at most $k-1$ for a proper nonempty subset of the ring, and five for the whole ring. Including the center adds $k$ edges, hence at most $2k$ in total. The planar theorem applies. The independent [enumeration](check.py) finds 52 simple cycles, five squares, and no cycle enclosing the center shorter than five. The proof above also handles non-simple variations.

This extends the example underlying Eq. (4.19) of [Building bases of loop integrands](https://arxiv.org/abs/2007.13905) from preferential routings to arbitrary circulation directions. For the distinction between existence of a representation and a power-counting basis see [full-color two-loop MHV integrands](https://arxiv.org/abs/1911.09106). No assertion is made that all nonplanar cuts at arbitrary order admit simultaneous matching inside this space. Proving that spanning assertion, or finding a cut that excludes it, remains necessary.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).

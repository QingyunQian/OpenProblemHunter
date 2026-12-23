# PC-12437 | A beta-series basis for the full three-loop traintrack cut

Here are analytic expressions for **22 independent closed cycles**. Sixteen use a local double series, four use products of beta values, and two periods vanish. The cycles span over $\mathbb Q$. Individual period values need not be independent, especially on a locus with extra algebraic classes. The series are convergent germs with a path prescription for generic external kinematics. The reference surface need not be realizable by external momenta.

[Cutting the traintracks](https://arxiv.org/pdf/2301.07834) derives the leading-singularity forms and leaves their contour integrals for further study. The [twistor construction](https://arxiv.org/pdf/2005.08771) also describes a four-sheeted projection using the middle loop. Here we keep the two **end** loops as parameters to get a double cover.

## 1. From external data to the coefficients

Use complex dual coordinates with squared distance $`D(U,V)=(U-V)\cdot(U-V)`$ in an orthonormal complex frame. Obtain the eight boundary points by cumulative addition of the eight momentum clusters. Name them in cyclic order $`A_1,A_0,A_2,B,C_2,C_0,C_1,D_*`$ so the end variables $X,Y$ see the triples $A,C$, and the middle variable $Z$ sees $`X,Y,B,D_*`$. Use the scalar integrand with numerator one and volume $d^4X\,d^4Y\,d^4Z$, dividing each small residue circle by $2\pi i$. Multiply the answer by any chosen external numerator and measure factors.

For the left triple let $`a_i=A_i-A_0`$ for $i=1,2$. Solve $`c\cdot a_i=a_i^2/2`$ for $c$ in their span and choose null $e,f$ in its orthogonal complement with $e\cdot f=1$. Then

$$
 X=A_0+c+xe-\frac{c^2}{2x}f,\qquad
 L_A=\det\begin{pmatrix}-2a_1^T\\-2a_2^T\\ f^T\\ e^T\end{pmatrix}.
$$

Use the identical rule for $`Y(y),L_C`$. The two null directions can be ordered either way and fixed locally. Define the hollow matrix

$$
 T_{ij}=D(U_i,U_j),\quad U=(X,Y,B,D_*),\qquad P(x,y)=x^2y^2\det T .
$$

This is a polynomial of bidegree at most $`(4,4)`$, since each coordinate occurs in at most two distance factors per determinant term and the squared distances have exponents between $-1$ and $1$ in either variable.

The answer in these conventions is **each period below multiplied by**

$$
 -\frac{1}{16 L_A L_C}.
$$

To check the sign take residues in order $`A_0,A_1,A_2,C_0,C_1,C_2,U_1,\ldots,U_4`$ with the differential of each denominator put first. For one end use coordinates given by the two differences of denominators and the $e,f$ coefficients $x,v$. The first denominator differentiated in $v$ gives $2x$ and the ordered triple residue is $`-dx/(2xL_A)`$. Passing $dx$ across the right triple gives one more minus. For the middle four equations the Jacobian rows are $`2(Z-U_i)^T`$, with Gram matrix $-2T$ on the cut. Choose the sheet $w$ by $`xy\det(\partial_Z D(Z,U_i))=4w`$. Thus $w^2=P$ and the form left after taking out the displayed factor is

$$
 \Omega_P=dx\wedge dy/w .
$$

For a question posed directly in this chart with unit coefficient the periods below apply without the prefactor.

For clarity about generic smoothness, compactify each end in the conformal quadric in $\mathbb P^5$, using the null lift $`(1,X^2,X)`$ with pairing $`X\cdot Y-(X^2+Y^2)/2`$ on this chart. Multiplying the end lifts by $x,y$ gives quadratic parametrizations. Each triple cuts out a general plane conic on that quadric, since the polar plane is spanned by three general points of its own null conic. For fixed non-null-separated $`B,D_*`$ take the Schur complement of their Gram block. Up to scale the branch equation becomes

$$
 u^2 v^2-(u\cdot v)^2=0
$$

in the projections of the end lifts to the four-space perpendicular to this block. Projection to its projective space is submersive away from the center and the locus where both coordinates along the block vanish, all avoided by a general end conic by dimension. The determinant hypersurface is smooth except at proportional pairs or totally isotropic pairs, each of codimension at least three in the product of projective three-spaces, by differentiation. General independent plane sections on the two quadrics avoid those strata and meet the smooth locus transversely (successive general hyperplanes from each factor are base-point free). This verifies the smooth case at generic data, including the points outside the affine chart.

## 2. The reference and four product periods

Put $`F(x)=1-x^4`$, $`P_0=F(x)F(y)`$. Start at $`P_d=P_0-d`$ for a sufficiently small real $`d>0`$. Homogenize in both variables throughout. The sixteen ordinary nodes of the double cover at $d=0$ smooth, with no other singularities by compactness. Write $`P=P_0+R=P_d+Q`$, so $R=Q-d$.

On $`z^2=F(x)`$ use the two oriented cycles obtained by lifting the paths $`(a,0,b)`$ with $`(a,b)=(1,i),(i,-1)`$, positive square root at 0 on the outward traversal from $a$ to $b$, returning on the other sheet. Make small detours on the elliptic surface to avoid the four ramification points. Use the same cycles for $y$. On each product use $`w=z_x z_y`$ at $R=0$, and continue by the binomial branch for $`|R|<|P_0|`$ on the compact tori. These are parametrized cycles, integrated with their multiplicities.

Define

$$
 T_{ab}(k,n)=\frac{b^{k+1}-a^{k+1}}{2}
 \operatorname{Beta}\left(\frac{k+1}{4},\frac12-n\right).
$$

For choices $`(a,b),(c,e)`$ from the above list the period is

$$
 \boxed{\displaystyle
 \sum_{n\ge0}\binom{-1/2}{n}\!
 \sum_{k,l\ge0}[x^ky^l]R^n\,T_{ab}(k,n)T_{ce}(l,n).} \tag{1}
$$

The inner sums are finite. Expand the square root on the product contour. The one-variable integral is twice the radial difference, with substitution $x^4=t$ on each ray. For $`n>0`$ the beta value means analytic continuation, including zeros from the reciprocal gamma factor. Indeed near a branch point the integrand $x^k dx/z^{2n+1}$ has a Laurent series in even powers of $z$ times $dz$, hence zero residue. In shrinking the detour the divergent endpoint powers cancel against its primitive and there is no constant from the small arc. This is precisely the finite part obtained by subtracting endpoint powers in the Euler beta integral. This argument avoids integrating a divergent series on an undeformed path.

## 3. Sixteen local periods

For each ordered pair $a^4=b^4=1$ use $`s=F(x),t=F(y)`$, $`x=a(1-s)^{1/4}`$, $`y=b(1-t)^{1/4}`$ with unit branches at zero. At $`P_d`$ take the disk

$$
 t=\bar s,\quad |s|\le\sqrt d,\quad w=+i\sqrt{d-|s|^2}
$$

with the complex orientation of the $`s`$-plane, returning over the same disk with opposite orientation and opposite square root. The glued sphere is smooth in the cover. Put

$$
 H_n(s,t)=\frac{ab}{16}(1-s)^{-3/4}(1-t)^{-3/4}
 Q\big(a(1-s)^{1/4},b(1-t)^{1/4}\big)^n .
$$

The continued period is

$$
 \boxed{\displaystyle
 -4\pi\sum_{n\ge0}\frac{(-\partial_d)^n}{n!}
 \sum_{k\ge0}[s^kt^k]H_n\,
 d^{k+1/2}\operatorname{Beta}(k+1,1/2).} \tag{2}
$$

Hold the coefficients of $Q$ fixed under differentiation. Thus the operator on each monomial is simply $`(-1)^n\binom{k+1/2}{n}d^{k+1/2-n}`$ after dividing by $n!$.

For the proof, integrate a small positive Leray tube of the sphere with ambient form $`2\,dw\wedge dx\wedge dy/(w^2-st+d-Q)`$ divided by $2\pi i$. Its residue is $`\Omega_P`$. On this **fixed compact tube** expand in $Q$ of sufficiently small norm. The $`n`$th coefficient replaces the simple pole by $`(-\partial_d)^n/n!`$ applied to it with numerator $Q^n$. For the simple pole use the disk formula, now with weight $`H_n`$. Angular integration leaves $s^kt^k$ alone. On the first disk $ds\wedge dt=-2i\rho\,d\rho\wedge d\theta$, and the two disks contribute equally. This gives exactly (2), with leading term $-\pi ab\sqrt d/2$. The inner series is normally convergent for small $d$ on the chosen square-root branch. The tube expansion proves convergence in $Q$ for the indicated order of summation. The same choice of sufficiently small $d$ works for (1) since the product contours were fixed first.

## 4. Completeness and continuation to the physical polynomial

Add the inverse images of one generic vertical and one generic horizontal ruling. Both have period zero, with intersection matrix having diagonal zero and off-diagonal 2. They can be chosen away from the small node disks and the projected loops. The sixteen disjoint spheres each have square $-2$ by the local real sphere model of the complex quadric, where multiplication by $i$ identifies tangent and normal planes with reversed induced orientation. They miss the four product cycles for small $d$.

The two elliptic cycles intersect once up to sign, as can be seen by bending the projected arcs so they share only the branch endpoint, where the lifted lines meet transversely. At $d=0$ away from the nodes the product map is the free quotient by simultaneous change of signs. Each sign involution acts by $-1$ on elliptic first homology. Thus the intersection of two pushed product cycles is twice their product-surface intersection, by summing over the two deck transformations. This nonsingular four-by-four block persists for small $d$ by perturbing the representatives away from the nodes. The three blocks prove independence. A smooth $`(4,4)`$ double cover is K3 by the double-cover canonical formula and the splitting $`\mathcal O\oplus\mathcal O(-2,-2)`$ of its pushed structure sheaf. Equivalently the genus-nine branch gives Euler number $`8-(2-18)=24`$, hence $`b_2=22`$ since $`b_1=0`$. This proves completeness without claiming a unimodular basis.

Finally substitute the determinant coefficients from §1. To specify a branch even far outside both series disks, use the pencil $`P_d+\lambda(P-P_d)`$ from 0 to 1. Avoid the finitely many singular parameters, obtainable by eliminating the branch equation and its two first derivatives in projective charts. Take the real segment with small upper semicircles around any singular points on it, excluding other singularities from the disks. Transport all cycles along it. The smooth projective family has holomorphic period germs along this path. Explicitly substitute $`Q=\lambda(P-P_d)`$ and $`R=-d+\lambda(P-P_d)`$ into (1)–(2), reexpand at zero and continue the coefficients by

$$
 c'_j=\sum_{n\ge j}\binom nj c_n\,\delta^{n-j}
$$

for steps $\delta$ shorter than half the distance to the nearest singular parameter. Compactness permits finitely many steps. This gives analytic expressions in the external data involving only coefficient extraction, beta values, powers and convergent sums. Other paths implement the usual monodromy. No integration contours remain to be evaluated numerically.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).

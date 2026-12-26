# Exact joint spectra miss the order of pinches, with arbitrarily large isospectral families

## A counterexample to inverse spectral recovery

The negative answer uses a feature that a real list of joint eigenvalues cannot detect. An antiunitary operator can reverse the order in which the reduced Hamiltonian flow traverses a singular fiber. To prevent a classical isomorphism from undoing this reversal, I give three marked points on the fiber different linear expansion rates.

The first construction uses the usual Toeplitz multiplication operators for the second observable with no remainder. The last section amplifies the ambiguity independently in several spectral bands. Both constructions use the compact case of [Le Floch and Vũ Ngọc](https://arxiv.org/pdf/2104.06704), Definition 3.2. The proof needs no inverse spectral theorem or global realization theorem for prescribed invariants.

### 1. A projective surface with controlled circle action

Let $`z,w`$ be affine coordinates on $`\mathbb{CP}^1\times\mathbb{CP}^1`$. Choose distinct real numbers $`x_j`$ and put $`p_j=i x_j`$. Take the graph closure $`M`$ obtained by adjoining a projective plane for each triple

```math
[z-p_j:w:zw].
```

In homogeneous coordinates $`z=Z_1/Z_0,\ w=W_1/W_0`$ the entries are
$`(Z_1-p_jZ_0)W_0,\ Z_0W_1,\ Z_1W_1`$. The only indeterminacy of that factor is $`(p_j,0)`$. Locally the last coordinate is redundant and the first two give the ordinary point blowup with direction $`[z-p_j:w]`$. In particular $`M`$ is smooth, connected, compact and complex two-dimensional.

Equip it with the restriction of the product Fubini–Study form using coefficients one on the two original factors and positive integers $`l_j`$ on the added factors. Use $`i\partial\bar\partial\log(1+|z|^2)`$ on the line and the analogous convention on the planes. This gives a Kähler form $`\omega`$ with prequantum line bundle $`L`$ obtained by restricting the exterior product of the corresponding hyperplane powers with their standard metrics.

Rotate $`w`$ by $`e^{it}`$ and the last two coordinates in every added factor by the same phase. With $`\iota_{X_J}\omega=-dJ`$, the moment is

```math
J=\frac{|w|^2}{1+|w|^2}
 +\sum_j l_j\frac{(1+|z|^2)|w|^2}
 {|z-p_j|^2+(1+|z|^2)|w|^2}.
\tag{1}
```

The fractions refer to homogeneous moment maps, so they extend on the graph. The action has period $`2\pi`$ and is effective. It fixes the two sections (proper transforms of $`w=0,\infty`$) at $`0`$ and $`J_{\max}=1+\sum l_j`$, and the points $`P_j`$ with direction $`[0:1]`$ on the exceptional lines, at $`J=l_j`$.

An explicit description of reduction is useful. For each interior momentum $`a`$, projection onto $`z`$ gives a homeomorphism

```math
J^{-1}(a)/S^1\longrightarrow\mathbb{CP}^1 .
```

Indeed for $`z\ne p_j`$ equation (1) increases strictly from zero to $`J_{\max}`$ along the radial coordinate, including in the chart at $`z=\infty`$. Above $`p_j`$ the exceptional sphere supplies the interval $`[0,l_j]`$, and the proper transform of the old vertical line supplies $`[l_j,J_{\max}]`$, meeting only at $`P_j`$. Each interior level on either piece is one circle. This proves continuous bijectivity from a compact quotient. Away from the isolated fixed points this identification is smooth with smooth inverse by the radial derivative, also on the exceptional sphere in coordinates $`(z,w/(z-p_j))`$. The reduced area form there gives the complex orientation in $`z`$. For example the projection to $`z`$ is holomorphic, and on the complex line orthogonal to the complexified orbit direction its derivative is a complex isomorphism. That line represents the reduced tangent plane.

### 2. The second integral and all singularities

On the base sphere put $`X=2\operatorname{Re}z/(1+|z|^2)`$, $`Y=2\operatorname{Im}z/(1+|z|^2)`$, and $`Z=(1-|z|^2)/(1+|z|^2)`$. Take any smooth $`c(J)`$ with $`|c|\le1/10`$ and define

```math
H=X(1+c(J)Y).
\tag{2}
```

It commutes with $`J`$. On each reduced sphere the height has just two nondegenerate extrema. In fact the Lagrange multiplier equations give $`Z=0,\ X\ne0`$ and $`2cY^2+Y-c=0`$, with a unique root in $`(-1,1)`$. The derivative of this polynomial is positive on that interval. Equivalently the Hessian at an extremum on the sphere is the restriction of the ambient Hessian (norm $`|c|`$) minus a scalar of magnitude $`|(1+cY)/X|\ge9/10`$. These points are off the equator $`X=0`$ that contains all the marked points. Thus the free part has only transversally elliptic singularities and regular points. On the fixed sections $`J`$ has a definite normal quadratic form from its nonzero normal weight. The restriction of $`H`$ has the same two Morse extrema as above. This gives elliptic-regular and elliptic-elliptic singularities, since at an extremum the invariant quadratic part has no mixed term between the fixed tangent plane and the rotating normal plane.

At $`P_j`$ use $`w=v,\ z=p_j+uv`$. The weights on $`(u,v)`$ are $`(-1,1)`$. Write $`Q_j=1+x_j^2`$. At the point the form is $`iA_j\,du\wedge d\bar u+iB_j\,dv\wedge d\bar v`$, with

```math
A_j=l_j/Q_j,\qquad B_j=1+\sum_{h\ne j}l_h Q_j/(x_j-x_h)^2 .
```

Indeed the exceptional projective coordinates are $`[u:1:p_j+uv]`$. The other projective factors have first-order variations in the $`v`$ direction only, and $`dz=0`$ there. The quadratic parts are

```math
J-l_j=-A_j|u|^2+B_j|v|^2,\qquad
H=2d_j\operatorname{Re}(uv),\qquad
d_j=(1+c(l_j)2x_j/Q_j)/Q_j .
\tag{3}
```

Here equality in (3) denotes equality to quadratic order. The linearized Hamiltonian matrices commute. Their combination for $`sJ+rH`$ has eigenvalues

```math
\pm r \rho_j\ \pm i s,\qquad \rho_j=d_j/\sqrt{A_j B_j},
\tag{4}
```

with independent signs. This follows directly in coordinates $`(u,\bar v)`$ and their conjugates. For nonzero $`s,r`$ this is a regular focus quartet. Its symplectic centralizer is two-dimensional since a commuting matrix is diagonal in the four simple eigenlines with opposite entries on symplectically paired lines. Thus the pair spans a focus-focus Cartan algebra. This proves nondegeneracy. The singularity list also proves generic independence.

### 3. A directed cyclic invariant

At momentum $`a=l_j`$ the reduced level $`H=0`$ is the circle $`X=0`$. Its marks are exactly the points with $`l_h=a`$. Each open arc between consecutive marks lifts to a cylinder of regular orbits, and the circle fiber collapses at each mark. The arcs all have the same cyclic orientation under reduced $`H`$ flow because their symplectic orientations agree in the base coordinate and $`dH=(1+cY)dX`$ on the reduced equator. This orientation is independent of $`c`$.

A symplectomorphism with $`(J,H')\circ\Phi=(J,f(J,H))`$ and $`f_H>0`$ intertwines the circle actions. It must send the focus set at $`a`$ to itself and satisfy $`f(a,0)=0`$. On the quotient it carries the circle to the circle preserving its directed arcs, by the positive derivative. It therefore induces a cyclic shift. At every mark the relation between linearized Hamiltonian fields is conjugacy of the target $`H'`$ matrix with $`f_J X_J^{\rm lin}+ f_H X_H^{\rm lin}`$, with derivatives evaluated at the **same** base point $`(a,0)`$. Hence the ordered list of positive rates in (4) is preserved up to cyclic shift and common positive factor. If the two unordered lists agree, the factor must be one.

For the promised pair take three centers $`x=-1,0,1`$, all $`l=1`$, and $`c=\pm1/10`$ constant. For the positive sign the squared rates in the displayed order are

```math
81/700,\qquad 1/3,\qquad 121/700 .
```

The other sign reverses them. A reversal of three distinct marks is not a cyclic shift. This proves inequivalence under every allowed isomorphism. Classical permutations of focus labels occur also in [Tang's affine examples](https://arxiv.org/pdf/2401.10881). Here the next step establishes equality of actual spectra.

### 4. Exact Toeplitz quantization

Assume the weighted centers are invariant under conjugation, as they are in the example. Complex conjugation of the original coordinates together with conjugation and permutation of the corresponding added factors defines an antiholomorphic isometry $`\tau`$ of $`M`$ with $`\tau^*\omega=-\omega`$. It fixes $`J,X`$ as functions and negates $`Y`$. The same operations on the hyperplane bundles induce an antilinear metric lift squaring to one. Thus on $`\mathcal H_k=H^0(M,L^k)`$ there is an antiunitary $`\mathcal C`$ intertwining compressed multiplication $`T_k(g)`$ with $`T_k(g\circ\tau)`$ for real $`g`$. The orthogonal projection commutes with this real structure because both the measure and the space of holomorphic sections are preserved.

For the first operator take $`\widehat J_k`$ to be the infinitesimal circle weight divided by $`k`$, in the pullback sign convention. For clarity, in the dense chart with base and fiber first homogeneous coordinates nonzero and all $`z\ne p_j`$, use the zero-weight local frame from the first homogeneous coordinates in all factors. A holomorphic section is represented by a holomorphic function and the weight operator is $`w\partial_w/k`$. The frame metric is $`e^{-kP}`$ with

```math
P=\log(1+|z|^2)+\log(1+|w|^2)
  +\sum_j l_j\log\big(|z-p_j|^2+(1+|z|^2)|w|^2\big).
```

As $`w\partial_wP=J`$, the operator is $`J+k^{-1}\nabla_{\mathcal V}`$ where $`\mathcal V=w\partial_w`$ denotes the global holomorphic vector field generated by the complexified action, and $`\nabla`$ is the Chern connection of $`L^k`$. The identity extends by smoothness. For holomorphic sections $`s,t`$, using a metric linear in the first argument, $`\mathcal V(s,t)=(\nabla_{\mathcal V}s,t)`$ because $`\nabla_{\overline{\mathcal V}}t=0`$. Integrating by parts on the compact surface gives

```math
\widehat J_k=T_k(J-k^{-1}\operatorname{div}\mathcal V)
\tag{5}
```

with divergence relative to the Kähler volume. Thus it is a Toeplitz operator with principal symbol $`J`$ and is self-adjoint by unitarity of the circle representation. The antiunitary $`\mathcal C`$ preserves each weight space, since it conjugates the circle to its inverse and conjugates its scalar eigencharacters. Equivalently the local weight operator commutes with conjugation.

For the triple example use $`\widehat H_{\pm,k}=T_k(H_\pm)`$. These are self-adjoint and commute exactly with $`\widehat J_k`$ by invariance of $`H_\pm`$ under the circle. They are exchanged by $`\mathcal C`$. Joint eigenvalues are real, so the antiunitary bijects the corresponding joint eigenspaces. This gives identical spectra, with multiplicity, for every $`\hbar=1/k`$. In particular the Hausdorff error on every compact window is zero. This alone answers the question.

### 5. Independent reversals in separated bands

Here is a stronger failure of recovery. Fix any positive integer $`b`$. In group $`a=1,\dots,b`$ choose $`x=\pm(2a-1),\pm2a`$ with $`l=a`$. For each group choose $`0<\delta_a\le1/10`$ small so its four rates at $`c(a)=\delta_a`$ are distinct. This is always possible. By (4) the rates are positive affine functions of this parameter with intercepts depending on the centers and slope-to-intercept ratios $`2x/(1+x^2)`$ distinct within the group. There are only finitely many forbidden values. Changing the sign gives precisely the reversed list by the symmetry of the metric. The four entries are distinct, so reversal cannot be obtained by a cyclic shift.

Take smooth nonnegative bumps $`\chi_a`$ supported in $`|J-a|<1/4`$, bounded by one and equal to one at $`a`$. For each sign vector $`\sigma`$ set $`c_\sigma=\sum_a\sigma_a\delta_a\chi_a`$ in (2). Section 3 separates all $`2^b`$ systems. We next give them exactly the same spectrum.

Use the circle weight decomposition for (5). On a block with $`\widehat J_k=\mu`$, take the block of $`T_k(H_{+})`$ for the all-positive choice unless $`|\mu-a|<1/3`$ for a negative sign $`\sigma_a`$. In that case take its $`\mathcal C`$ conjugate instead. Either choice is self-adjoint on that block and has the same eigenvalues. The resulting operator commutes with the common weight operator.

It remains essential to check the Toeplitz requirement, since the block selection itself is discontinuous. For a smooth multiplier $`g`$ supported where $`|\mu-J|\ge1/12`$, holomorphic sections $`s,t`$ with $`\widehat J_k s=\mu s`$ satisfy

```math
\int g(s,t)=-k^{-1}\int\operatorname{div}
   \left(\frac{g\mathcal V}{\mu-J}\right)(s,t)
```

by the same integration by parts as in (5), with $`\mathcal V`$ the holomorphic field. The quotient is defined as zero near the excluded level. Iteration gains $`k^{-N}`$ for every fixed $`N`$, with uniform constants for the finitely many bump symbols. On any given block the selected symbol agrees with $`H_\sigma`$ except for such distant bumps. Since all terms preserve the blocks, the operator norm of the total error is their maximum, also $`O(k^{-\infty})`$. The constructed observable is therefore $`T_k(H_\sigma)+O(k^{-\infty})`$, a Berezin–Toeplitz family in exactly the sense of Appendix A of the cited inverse spectral paper.

A single antiunitary reversal would only produce a pair. The weight-space estimate permits independent reversals, and for $`b\ge2`$ even a simultaneous reversal of all cyclic orders does not account for all the ambiguity.

### Scope

The two catalog questions [PC-13188](https://openrsi.foundation/openrsi-physics/commons/p/PC-013188/) and [PC-14427](https://openrsi.foundation/openrsi-physics/commons/p/PC-014427/) ask opposite forms of the same implication. These examples disprove determination and establish existence, respectively. The ambiguity concerns several pinches **in one fiber**. It leaves open the restriction to two pinches and is compatible with recovery results in the simple setting.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

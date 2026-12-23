# Surface density for sticky projections on prescribed moving straight lines

## Revised result

The constraint set prescribes F_t(y,r)=a(y)+t b(y)+r n(y). Each ruling has common transverse velocity, so collisions reduce to independent one-dimensional projections. A positive surface Jacobian gives the density of the simultaneously formed annular sheet. Cross-ruling collisions and generic two-dimensional first singularities are excluded.

### Completion of the projection and surface calculation

This restriction excludes the mechanism in [Bressan and Nguyen](https://arxiv.org/abs/1312.1636). A potential flow would have $`D^2\psi\,n=u_r n`$ along the straight rulings, a special eigenvector geometry. The constant-$`\lambda`$ threshold occurs on the entire sphere at once, outside the generic scenario of Bressan, Chen and Huang, CMP 406 (2025) 288, Thm. 5.1 (A1)–(A2).

Assume a compact occupied strip and bounded smooth velocities. Normalize each nonempty fiber and use cumulative mass coordinates. The inverse distribution is jointly measurable by its rational sublevel tests. Integrate the free scalar map from zero in this coordinate. Its greatest convex minorant is the supremum over rational slopes $p$ of the lines with intercept $`\inf_z(H(z)-pz)`$, where $H$ is this primitive and rational $z$ including endpoints suffice by continuity. The right derivative by difference quotients gives a jointly measurable version of the projection up to null endpoints. Use right time derivatives in the mass-space sense of [Natile and Savaré, Thm. 2.6](https://arxiv.org/abs/0902.4373), two-sided almost everywhere. Projection is nonexpansive, so the fiber norm of any difference quotient is bounded by the initial velocity norm plus the translation bound. Conditional expectation also bounds speeds by the initial supremum. These estimates and finite mass allow differentiation of smooth test integrals by dominated convergence. As $t\downarrow0$ position converges in mass norm and the conditional momentum formula below converges to initial momentum by the same bound.

Choose $`R>a_0+T\max_{y,|q|\le a_0}|c(y)-\lambda q+\gamma q^3|`$. In the skew normal sum each rotation plane contributes $`|x_{\rm plane}|^2/(r^2+t^2\omega_j^2)`$ and every kernel coordinate contributes $`x_k^2/r^2`$, including the extra one in odd dimension. Also $`(s^2)'=1/(\gamma t^2)>0`$ after onset. For a tangent orthonormal frame $E$ put $A=R+tc$, $`D=(AI+t\Omega)E+t y(\nabla_S c)^TE`$. The area factor is $`\sqrt{\det(D^TD)}`$. If $Dz=0$, multiplication by $`(Ez)^T`$ gives $`A|z|^2=0`$, proving strict positivity. In the plane it equals $`\sqrt{A^2+t^2(c'-\omega)^2}`$. The curl cannot vanish everywhere for $\omega\ne0$ because the period integral of $c'$ vanishes.

Here is a class of smooth data in every dimension $d\ge2$. It includes vortical data with finite total mass, nonparallel collision directions, transverse motion and a shock born with zero mass which subsequently accretes from both sides. No scalar velocity potential is required. The restriction is that a moving family of material lines stays embedded through the time of interest.

## Transport minimization

Take a compact $`(d-1)`$-dimensional label manifold $Y$ with smooth volume $dy$, interval $I$, and smooth data $`a(y),b(y),n(y)`$ with $`|n|=1`$. Assume

$$
 F_t(y,r)=a(y)+t b(y)+r n(y)
$$

is an embedding on the used strip for $0\le t\le T$. Enlarge the strip at the outset to include all free positions. Give the label $`(y,r)`$ mass $`\mu=w(y,r)\,dy\,dr`$ and initial velocity $`b(y)+u(y,r)n(y)`$. The initial spatial density is $`w/|\det DF_0|`$ in volume coordinates. Choose positive smooth weights in the interior tapering smoothly to zero at the ends.

At time $t$ minimize the squared transport error

$$
 \frac12\int |X(y,r)-F_0(y,r)-t(b(y)+u(y,r)n(y))|^2\,d\mu
$$

over $`X=F_t(y,R(y,r))`$ with $`R(y,\cdot)`$ nondecreasing. Use a closed strip or extend the scalar variable to the whole line. Projection cannot leave the interval of free scalar values. This is a closed convex set in the mass Hilbert space since $`F_t`$ is affine in its last variable. It specifies no shocks or collision times. The unique minimizer is the fiberwise weighted isotonic projection of $r+t u$. For direct evaluation take cumulative mass on each line, integrate the free scalar positions in that coordinate, take the greatest convex minorant and differentiate. This construction also shows measurability in $y$.

## Why it is sticky in physical space

Use the one-dimensional projection theorem of [Natile and Savaré](https://arxiv.org/abs/0902.4373) on almost every line, normalizing line mass if necessary. It states that for initially ordered material labels the projections of the ballistic maps give the sticky semigroup. Flat blocks cannot split, and the time derivative is the conditional average of the initial velocity over each current block. Equivalently for a discrete approximation, merge neighboring blocks whenever their free barycenters are out of order. A block moves at its averaged velocity until the next collision, and at a merger its barycenter is the mass-weighted average of the incoming barycenters. The continuous projection is the mass-coordinate limit.

By embedding, equality of two physical positions requires identical $y$ and the same projected radius. Hence the one-dimensional collision rule accounts for **all** encounters. On every block the physical velocity is $b+n\bar u$. This is the full vector momentum divided by mass. Velocities stay constant before collision. The lost kinetic energy at a merger is half the incoming mass-weighted variance of the longitudinal velocities, since the transverse velocities coincide. Permanent sticking on each line is permanent sticking in space.

For completeness define $`\rho_t=X_{t\#}\mu`$ and $`v_t(X_t)=\dot X_t`$. Then $`v_t(X_t)=\mathbb E_\mu[v_0\mid X_t]`$. Mass conservation follows by the chain rule on paths. For a smooth compact test $\varphi$,

$$
 \int v_t\varphi\,d\rho_t=\int v_0\,\varphi(X_t)\,d\mu,\qquad
 \frac{d}{dt}\int v_0\,\varphi(X_t)\,d\mu=
 \int v_t(v_t\cdot\nabla\varphi)\,d\rho_t .
$$

The second equality uses the same conditional expectation. These are the weak pressureless equations including the singular momentum. A plateau $`[r_-,r_+]`$ at $`R_*(t,y)`$ produces a sheet $`\Sigma_t(y)=F_t(y,R_*)`$ with surface density

$$
 \sigma_t(\Sigma_t(y))=
 \frac{\int_{r_-}^{r_+}w(y,r)\,dr}{J_{d-1}\Sigma_t(y)} .
$$

The Jacobian is relative to $dy$. This follows directly by the area formula wherever the sheet is a smooth graph.

## Explicit formation from smooth vortical data

Use $Y=S^{d-1}$, $`n(y)=y`$, $a=0$, $`b(y)=\Omega y`$ for a constant skew matrix, $r=R+q$, $`|q|<a_0<R`$, and

$$
 u(y,R+q)=c(y)-\lambda q+\gamma q^3,\qquad \lambda,\gamma>0.
$$

Use $`w(y,R+q)=w_0(y)w_1(q)`$ with $`w_1`$ even, positive inside and smoothly supported on the closed interval. Take $`T>1/\lambda`$ close enough that $`s(T)<a_0`$, where $`s(t)=\sqrt{(\lambda t-1)/(\gamma t)}`$ for $`t>1/\lambda`$. Choose $R$ large compared with all displacements so all radii stay positive. Embedding is exact here. The equation $`x=(rI+t\Omega)y`$ requires $`|(rI+t\Omega)^{-1}x|^2=1`$. In skew normal coordinates this is a sum of squared components divided by $`r^2+t^2\omega_j^2`$, strictly decreasing for $`r>0`$. It gives a unique smooth inverse on the image.

Until $1/\lambda$ the free scalar map is increasing. Afterwards replace the middle interval $`|q|\le s(t)`$ by $`R+t c(y)`$ and leave the tails ballistic. Indeed the centered displacement $`(1-\lambda t)q+\gamma t q^3`$ is odd, positive on the left half of that interval and negative on the right. Its weighted primitive lies above the chord and meets it at the endpoints. The tails are increasing and meet the plateau continuously. This proves the projection formula, including the absence of other shocks in this time interval. The sheet is

$$
 \Sigma_t(y)=(R+t c(y))y+t\Omega y .
$$

Its mass per solid angle is $`w_0(y)\int_{-s(t)}^{s(t)}w_1(q)dq`$, strictly increasing and positive after formation. The incoming odd parts cancel and the material sheet velocity is $`c(y)y+\Omega y`$.

For $\Omega=0$ and constant $c$ the velocity is a gradient. In two dimensions a nonzero rotation with angular component $`b_\theta=\omega`$ gives curl $`(\omega-\partial_\theta c)/r`$, nonzero somewhere for every smooth periodic profile when the rotation is nonzero. In higher dimensions use a rotation in one coordinate plane or nonconstant $c$, whose radial drift alone has a nonzero transverse derivative. Nonconstant $c$ also allows nonspherical sheets. Initial data can be extended smoothly through the vacuum away from the annulus. The construction is for the occupied material continuum.

The [open problem](https://arxiv.org/abs/2205.01143) permits a restricted data class. The extra moving-line condition explains why this does not contradict [multidimensional nonexistence and nonuniqueness examples](https://arxiv.org/abs/1312.1636). The method ceases to certify the dynamics if distinct material lines encounter each other in the occupied strip.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).

# PC-2875 · Prescribed transverse Hopf partners for arbitrary linear circle symmetry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Hopf-link partner for a prescribed Reeb orbit with rotation number greater than one](https://openrsi.foundation/openrsi-physics/commons/p/PC-002875/)

**Partial result**

The answer is affirmative for every positive multiple of the standard form invariant under $(z_1,z_2)\mapsto (e^{2\pi iat}z_1,e^{2\pi ibt}z_2)$ for a primitive integer pair $(a,b)$. The partner can always be chosen to be a symmetry orbit or fixed circle. I prove transverse link isotopy for the specified component, including at $1+1/k$, without dynamical convexity, nondegeneracy or a global section assumption.

No assertion for arbitrary nonsymmetric forms. The proof also gives persistence for nearby specified orbits when the constructed partner has nonzero local return index.

## The orbit space

Normalize the Hopf form $\alpha_0$ so in turn coordinates it is $s\,d\theta_1+(1-s)d\theta_2$, $s=|z_1|^2$. Write $\lambda=f\alpha_0$ with $f>0$, and let $V$ generate the action of the statement. Multiplying both weights by $-1$ changes no invariance condition. Let
$$
 M=\lambda(V)=f(as+b(1-s)).
$$
Then $\iota_V d\lambda=-dM$, the Reeb field $R$ commutes with $V$, and $M$ is constant along $R$. Away from fixed points $R$ is tangent to a symmetry orbit exactly at a critical point of $M$. At such a point $M\ne0$. A fixed circle itself is a Reeb orbit since $R$ is invariant and nonzero. Both coordinate circles are positively oriented whenever they are Reeb orbits, regardless of weight.

When $ab\ne0$ the orbit space is a sphere, parametrized off the poles by $s$ and $b\theta_1-a\theta_2$. Poles of weight of absolute value greater than one are cone points, necessarily critical by rotation invariance. On each sign region off the zero set of $M$, the form
$$
 \beta=\lambda/M=\alpha_0/(as+b(1-s))
$$
is a connection with nonvanishing area curvature downstairs, since $\beta(V)=1$ and $\beta$ is contact. With opposite weights the two regions are disks, each having one pole. A zero weight gives a single open disk, the missing circle upstairs being fixed. In the following, a pole of unit weight is an ordinary smooth point. In any disk region the absolute value of $M$ tends to zero at the missing boundary, hence has an interior maximum. On the positive sphere use the maximum and minimum, or arbitrary distinct fibers for a constant.

## Moving a regular disk

We give details of the contact coordinate changes used below. A regular point in a sign region can be moved to any other regular point there by a compactly supported Hamiltonian isotopy avoiding the cone points. Lift the Hamiltonian field horizontally for $\beta$ and add the vertical multiple that cancels the exact Lie derivative of $\beta$. This is a strict connection isotopy, hence a contact isotopy for $\ker\alpha_0$, extended by identity where appropriate.

A simple regular loop separating the marked poles can similarly be moved to a latitude, with area on one chosen side prescribed by the original loop. In a disk use the compact inner side. The latitude exists by continuity and strict increase of area through the radial family. Cone points stay fixed. An ordinary marked point on each required side can also be carried to its pole. Here are details for the area assertion. First move ordinary marks on each side to the desired poles by point moves, carrying the loop along. The smooth loop is isotopic to the chosen latitude in the punctured cylinder by the annulus theorem for simple curves on surfaces. Choose a compact annulus containing the isotopy away from the poles (and away from any missing boundary). Its two ends can be enlarged a little to leave collars. The moving loops need not initially preserve the area on the inner side. We correct this as follows.

Let $\psi_t$ be an ambient isotopy carrying the initial loop to the moving loops, stationary on collars, and let $D$ denote the initial inner subannulus. Prescribe a smooth positive area form $\omega_t$ agreeing with $\psi_t^*\omega$ on collars of the ends and of the initial loop, and with the original total area on each side. It can be chosen to equal $\psi_t^*\omega$ at times zero and one. For example multiply the pullback on each side by $\exp(c_t\chi)$, with $\chi\ge0$ positive off sufficiently small collars. The unmodified collars have uniformly smaller area than the desired total. Solve the strictly increasing scalar equation for $c_t$ on each side. Now transport $\omega_t$ to $\psi_t^*\omega$ by ordinary Moser interpolation on the **whole** annulus, with identity on end collars and identity at times zero and one. To see the primitive explicitly, for a difference $h\,du\wedge d\theta$ of total zero, integrate its angular mean in $u$ as the coefficient of $d\theta$, and take the negative periodic angular primitive of the mean-free part as the coefficient of $du$. Contract the interpolating positive form with the negative primitive to generate the transport. Precompose $\psi_t$ by the resulting diffeomorphism pulling $\psi_t^*\omega$ back to $\omega_t$. Its new moving loops have constant enclosed area. Their normal velocities therefore prescribe along each loop a tangential derivative of a Hamiltonian with zero integral. Integrate on the loop, then extend smoothly in a tubular neighborhood. Its Hamiltonian flow realizes the loop motion up to reparametrization and fixes the marks. This proves the required isotopy.

## The obstruction on the wrong side of a level

If the prescribed orbit is not a symmetry orbit or fixed circle, its projection is a simple regular closed trajectory, possibly traversed repeatedly. This follows by uniqueness for the quotient vector field. The swept torus $T$ is foliated by its symmetry translates. The vector $V-MR$ is a nowhere-zero invariant contact vector tangent to $T$. Its winding along the orbit in a global frame is exactly $\rho(P)$, since the derivative transports this vector and returns it to itself. In particular the rotation in this case is integral.

Suppose one side of the base loop is a compact disk free of cone points and contained in one sign region. Its lift is a solid torus about the regular fiber $K$ over an interior point, oriented positively transverse. Use the zero-linking longitude and positive meridian of $K$, and let the primitive slope of $P$ be $(q,p)$ in that basis. Put $c=-\operatorname{sl}(K)$. Then
$$
 \rho(P)=cq+p,\qquad \operatorname{sl}(P)=qp-\rho(P).                 \tag{1}
$$
Indeed the oriented characteristic vector on the boundary winds once on a meridian and $c$ times on the preferred longitude. Shrink the base disk to a tiny round disk about its center. The characteristic line stays nonsingular because the fiber is transverse. In a transverse tube the line projects along the core to the tangent of the small meridional circle. A radial push along the preferred longitude has linking zero while the global contact frame push has linking $\operatorname{sl}(K)$, giving the stated difference. Equivalently one can use disk coordinates from a global contact frame along the core, in which a constant-angle longitude has linking $\operatorname{sl}(K)$. The torus push of a slope has linking $qp$ by the longitude-meridian pairing. Pushing along a contact vector tangent to the torus gives this framing, and removing its winding gives (1).

Thus $qp=\rho(P)-1>0$. A nontrivial companion is impossible by Schubert's inequality $g(P)\ge |q|g(K)$ (push the slope slightly inside). For an unknotted companion necessarily $|q|=1$ or $|p|=1$, since the torus knot group with both absolute exponents greater than one surjects onto the nonabelian free product of the two corresponding cyclic groups. If $c>1$ there is still no possibility. Both negative signs give negative rotation. For positive signs $(q-1)p=cq-1$ excludes $q=1$ and $p=1$.

For clarity, the positive transverse regular fiber in a region with weights oriented so $M>0$ has self-linking $ab-a-b$. On a coordinate torus the contact angular vector has winding $a+b$ along this fiber in the frame $(-\bar z_2,\bar z_1)$, as seen by dividing the angular vector by the frame. The push has linking $ab$. The same calculation applies to any primitive transverse slope on a coordinate torus with its own winding numbers. Thus on the positive sphere with both poles exceptional a loop failing to separate them is impossible, by the nontrivial torus knot companion on the other side. In an opposite-weight disk orient the generator so its central weight is $a>0$ and the other weight $b<0$. If $a>1$ and the loop misses the central pole on its compact side, the companion is nontrivial for $|b|>1$. For $b=-1$ it has $c=2a-1>1$. This excludes the other obstruction.

## Choosing the pair

On the positive sphere we can now mark one critical fiber on each side of the regular level circle, taking the cone point whenever present. In the absence of a cone point use an interior extremum, which exists because the boundary value is constant and regular. In either disk use the same rule on the compact side and use the other disk's central cone point or a maximum of $|M|$ there, or the fixed circle in the zero-weight case. The zero level for opposite weights is already a coordinate torus and admits the same choice on its two sides. The preceding isotopies take the marked fibers to the two axes and $T$ to a coordinate torus.

Write the resulting slope as $(m,n)$ in the angular coordinates. The same winding calculation gives $\rho=m+n$ and $\operatorname{sl}=mn-m-n$, as the pushed-forward invariant vector spans the characteristic line. Consequently $(m-1)(n-1)=0$ and both entries are positive. The orbit can be straightened on the torus through embedded transverse curves. In fact the derivative in the primitive quotient angle has constant nonzero sign by transversality to the symmetry direction. Interpolate the lifted angular parametrization linearly to a straight one of the same slope. In quotient-angle parametrization the fiber speed is constant on each sheet over a given quotient point by invariance, so the distinct sheets are translates with fixed offsets. Interpolation preserves those offsets and positivity of the standard contact form. If $m=1$ shrink the second radius to zero, keeping the second axis as partner. For $n=1$ interchange roles. This gives the requested transverse isotopy.

Finally, a prescribed fixed or exceptional circle has the other marked circle as partner, chosen by the same extremum rule away from it. If the prescribed orbit itself is a regular symmetry fiber, orient weights so $M>0$ there. Its self-linking forces $(a-1)(b-1)=0$, so it can be marked at a unit positive pole by a point move. On the positive sphere the other pole can be occupied by a distinct critical fiber (choose the cone if present). In the disk case use the opposite region or fixed boundary as before. These moves also give the transverse link isotopy.

For the persistence statement assume the partner is isolated as a fixed point of its local once-around return and has nonzero fixed point index there. For sufficiently close forms the boundary degree on a small return disk persists, giving a partner as close as desired. If the prescribed orbit is continued as a nearby simple once-around orbit, the pair is transversely isotopic to the original by small graph interpolation in disjoint tubes.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002875/)

[Hryniewicz and Salomão, §6 including Theorem 6.4 and the qualification following it](https://arxiv.org/pdf/1712.01925), [Hopf-link question, Remarks 1.2–1.3](https://arxiv.org/pdf/2512.08190) and [global sections](https://arxiv.org/abs/1912.01078) give context. The only satellite estimate needed is [Schubert’s genus inequality in the form recalled at (2)](https://arxiv.org/pdf/1806.11151).

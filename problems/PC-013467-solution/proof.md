# Full local dimension of the saddle bifurcation locus

**Answer.** Yes. In a full coefficient component of complex dimension $`m`$, the dimension in every neighborhood of a bifurcation is $`2m`$.

The proof uses the continuation theorem for [PC-13466](https://github.com/QingyunQian/OpenProblemHunter/tree/4feb4f5ea951084fee13cd5caedf5c3f9abb9770/problems/PC-013466-solution) and gives a direct dimension argument. It does not require a theorem on open sets of persistent instability. After reduction to a quadratic homoclinic unfolding, we transfer large expanding sets of quadratic polynomials to parameters with limiting tangencies. The transverse size estimate comes from Harnack's inequality on the differences of vertical graphs.

The [line theorem](slices.md) strengthens the statement to the restricted bifurcation locus on almost every line through each given point. It also treats arbitrary strictly dissipative families.

## 1. Reduction, including the conservative hypersurface

Write $`J`$ for the Jacobian of one application of the map. Near any point of the bifurcation locus there are parameters with a unit-modulus periodic multiplier. Indeed on a ball without such multipliers all periodic points for each fixed iterate are simple and have constant type under continuation. There is no loss at infinity since the cyclic recurrence equations are finite over coefficients locally, with constant count $`d^n`$ for iterate $`n`$ including multiplicity [FM]. Thus all saddles persist.

Suppose a unit multiplier $`\xi`$ for an $`n`$-th iterate occurs at $`|J|=1`$. Its occurrence with that exact value is locally a holomorphic equation. For clarity, in the cyclic recurrence use one variable per factor in the repeated composition and the equations

```math
x_i=P_i(x_{i-1})-a_i x_{i-2},\qquad \prod a_i=J
```

where the product for $`J`$ is over one block. After dividing by leading coefficients, the leading terms in a graded order are pure powers of distinct variables. They are relatively prime, so division gives a free quotient with the usual monomial basis below those powers. The determinant of multiplication in this quotient by the characteristic polynomial of the return derivative evaluated at $`\xi`$ vanishes exactly when the multiplier occurs, including nonsimple fibers.

That determinant cannot vanish identically on any open part of the fiber $`J=J_0`$ with $`|J_0|=1`$. This fiber is connected in the full factor coefficients (solve for the last $`a_i`$), and we can even keep all $`a_i`$ fixed. Take $`P_i(X)=X^{d_i}+R^{d_i}`$ with $`R`$ large. For a cyclic solution its maximum modulus $`M`$ satisfies $`M\le 2R`$ for large $`R`$, by using the equation with the largest input, which gives $`M^{d_i}\le R^{d_i}+C M`$. Every input then has modulus at least $`R/2`$ by the same equations. Hence each derivative maps the cone $`|\delta y|\le |\delta x|`$ strictly inside itself expanding the first component by a large factor. Iterating the period matrix gives an expanding eigenvalue, and the other contracts by the determinant condition. This excludes $`\xi`$. The same argument works in monic centered coordinates.

It follows that the local zero hypersurface through the parameter cannot be contained in $`|J|=1`$. Otherwise on each local irreducible component $`J`$ would be constant by the open mapping principle, and by equal dimensions the component would contain an open subset of a fixed Jacobian fiber. Thus unit multipliers occur arbitrarily close off that real hypersurface. Every such parameter is a bifurcation. Indeed weak stability would force periodic types to persist [DL, Theorem 3.2], whereas hyperbolicity of all periodic points is dense by [BHI, Theorem 1.1]. For $`|J|>1`$ apply this to the inverse, which has the same saddle stability locus.

In the resulting dissipative direction use [PC-13466, theorem and Sections 1–8] on the open neighborhood in question. It gives a homoclinic tangency in any prescribed neighborhood of the bifurcation under $`|J|<1`$, with no degree-dependent restriction. Inversion exchanges the invariant manifolds and preserves tangencies. By [BHI] the contact cannot be persistent on a full parameter neighborhood. By [D, Corollary A.2] we obtain arbitrarily close a quadratic homoclinic tangency unfolding with nonzero derivative. The use of [BHI] in every multidegree is also explained in [D, Section 5, footnote 5]. These arguments use the full parameter family. Additional affine coordinate choices have no effect, since the normalizations by translations and nonzero scalings are local holomorphic changes with the usual extra conjugacy coordinates. In factor form, translations center the individual polynomials and scalings solve the cyclic leading-coefficient equations by extracting a local nonzero $`(d-1)`$-st root.

## 2. A quadratic family of return maps

Work on a holomorphic disk transverse to this last unfolding, with parameter $`t`$ centered at the contact. Use the dissipative direction. We record details of the return scaling since a vertical centering error can be larger than the entire parameter window.

Take the saddle return with multipliers $`u,s`$ in local unstable and stable coordinates. A finite excursion $`G`$ goes from a point near $`(a,0)`$ to one near $`(0,b)`$ with $`ab\ne0`$. The excursion may have different initial and final phases of the periodic orbit, by extending either end to the chosen phase. Use coordinates in which the local saddle return is

```math
(x,y)\mapsto (ux(1+xy A),sy(1+xy B)).
```

Here and below data are holomorphic in $`t`$. To recall the normalization, straighten and linearize the maps on both axes. If the transverse factors after removal of the multipliers are $`\alpha(y)`$ on the stable axis and $`\beta(x)`$ on the unstable axis, replace $`x,y`$ by $`x\prod_{j\ge0}\alpha(s^j y)`$ and $`y\prod_{j\ge1}\beta(u^{-j}x)^{-1}`$. The products are holomorphic units and the resulting relative errors vanish on both axes.

For $`N`$ local returns with final unstable coordinate $`X`$ and initial stable coordinate $`Y`$, write the initial unstable and final stable coordinates as $`U_N(X,Y),V_N(X,Y)`$. With $`e=u^{-N}`$ and $`b_N=s^N`$,

```math
U_N=e(X+o(1)),\qquad V_N=b_N(Y+o(1)) . \tag{2}
```

These hold with derivatives on slightly smaller fixed charts. Indeed solve one step for $`(x_i,y_{i+1})`$ from $`(x_{i+1},y_i)`$. The derivative at zero is diagonal with entries $`1/u,s`$, giving a strict contraction with constant $`\rho_0<1`$ in a small bidisk. Simultaneously updating the finite string with the two prescribed ends is a contraction. The factors vanishing on the axes give $`|x_i|\le C\rho_0^{N-i}`$ and $`|y_i|\le C\rho_0^i`$. Thus the product error in (2) is $`O(N\rho_0^N)`$, with derivative convergence by Cauchy estimates. See also [PC-8384, Section 1].

Choose $`a=a(t)`$ so $`\partial_x G_1(a,0)=0`$. Then $`q=\tfrac12\partial_x^2G_1(a,0)\ne0`$, and $`G_1(a,0)`$ has a simple zero in $`t`$. Solve the exact centering equation

```math
y_c=V_N(a,G_2(a,y_c)).
```

This is a contraction with $`y_c=O(b_N)`$. Select $`t=t_N(c)`$ by

```math
G_1(a,y_c)-U_N(a,G_2(a,y_c))=e^2 c/q . \tag{3}
```

For bounded complex $`c`$ there is a unique nearby solution, tending to zero uniformly, by simple-zero perturbation of $`G_1(a,0)`$. All quantities in (3) are evaluated at the variable $`t`$. The map from $`c`$ is locally biholomorphic for finite large $`N`$ and injective, since the equation determines $`c`$.

Choose $`\sup|us|<\rho<1`$ on a small closed parameter disk. In the outgoing chart put

```math
(x,y)=(a+e z/q,\ y_c+e^2\rho^N w).
```

Apply $`G`$ and then the $`N`$ local returns. In these rescaled coordinates the resulting iterate $`R_{N,c}`$ tends on arbitrary fixed bounded sets to

```math
Q_c(z,w)=(z^2+c,0). \tag{4}
```

In fact the final first coordinate $`a+e z'/q`$ solves

```math
G_1(x,y)=U_N(a+e z'/q,G_2(x,y)).
```

Subtract (3) and divide by $`e^2/q`$. The leading equation is $`c+z^2=z'+o(1)`$. The residual linear term costs $`O(|b_N/e|)`$, the vertical perturbation costs $`O(\rho^N)`$ and $`\partial_Y U_N=e\,o(1)`$ handles the $`O(e)`$ change in $`G_2`$. The simple limiting equation gives the bounded solution uniformly by Rouché, hence the actual orbit by (2). The final second coordinate differs from $`y_c`$ by $`O(|b_N e|)`$, negligible on the scale $`|e|^2\rho^N`$. Convergence holds holomorphically, so also with derivatives on smaller sets. Each finite return is locally invertible, despite the singular limit.

## 3. A large family of vertical graphs

Fix $`0<\eta<1/4`$. Write $`P_c(z)=z^2+c`$. By Shishikura [S, proof of Theorem B, Section 1], choose $`c_0\in\partial M`$ with a compact forward invariant expanding set $`E`$ of Hausdorff dimension greater than $`2-\eta`$ for $`P_{c_0}`$. Here $`M`$ is the Mandelbrot set. We use the hyperbolic dimension assertion in that proof, not merely the dimension of the whole Julia set.

Take a fixed block length $`l`$ so $`P=P_{c_0}^l`$ has $`|P'|>5`$ on $`E`$. Expansion in spherical metric also gives this in Euclidean metric by compactness after increasing $`l`$. Take a uniform small radius $`r`$ about each $`x\in E`$ on which $`P`$ differs from its affine part in derivative by less than one. Thus two distinct $`E`$ itineraries must separate by at least $`r`$ at some time for the block dynamics.

For any holomorphic map $`A`$ sufficiently close to $`(P(z),0)`$ on a fixed neighborhood of $`E\times\{|w|\le1\}`$, prescribe $`w_0=w`$ and require the consecutive iterates to satisfy

```math
|z_i-P^i(x)|\le r/4,\qquad |w_i|\le1,\qquad i\ge0 .
```

This defines a vertical graph $`z_0=g_{x,A}(w)`$. Indeed on the successive disks solve $`A_1(z_i,w_i)=z_{i+1}`$ for $`z_i`$ by the local inverse and use $`A_2`$ for $`w_{i+1}`$. The inverse takes the disk into the smaller interior by the expansion bound and Rouché, its first derivative in $`z_{i+1}`$ is below $`1/2`$ and its derivative in $`w_i`$ is small. Both derivatives of the second output are small. The simultaneous update of all $`(z_i,w_{i+1})`$ is a strict sup-norm contraction, say with constant $`3/4`$. It yields holomorphic dependence on $`w`$ and holomorphic parameters by uniform iteration. It also gives continuity in $`x`$, since a fixed number of updates at the first site uses only a finite segment. The same construction holds if the centers form a forward sequence with sufficiently small errors in $`P(x_i)=x_{i+1}`$.

For the polynomial limit with parameter $`c`$ close to $`c_0`$ these graphs for $`Q_c^l`$ are constants $`x(c)`$, with $`x(c_0)=x`$. For $`A=R_{N,c}^l`$ denote them by $`g_x(c,w)`$. All block iterates used here are defined on fixed neighborhoods by (4), since $`l`$ is fixed. For distinct labels the graphs over any one $`w`$ have different values, by orbit separation. We have, after shrinking the $`c`$ disk and choosing $`N`$ sufficiently large,

```math
C^{-1}|x-y|^{1+\eta}\le
 |g_x(c,w)-g_y(c,w)|
 \le C |x-y|^{1-\eta}. \tag{5}
```

To see this, interpolate the block map linearly from $`(P(z),0)`$ to $`A`$ with a complex multiplier $`\tau`$ on their difference. We can allow $`|\tau|<R`$ for any prescribed large fixed $`R`$ by taking the perturbation small. For any fixed $`w`$ the graph difference is nonvanishing throughout this disk, equals $`x-y`$ at zero, and has a uniform upper bound. Apply Harnack at $`\tau=1`$ to the logarithm of a larger constant divided by its modulus. The factors $`(R+1)/(R-1)`$ and its reciprocal can be made closer to one than $`\eta`$. This proves (5). The upper estimate also bounds the $`w`$ derivative of the difference on smaller disks by Cauchy's formula.

We will need approximation by actual stable manifolds. Close a sufficiently late near return of the $`P`$ itinerary of $`x`$ by repeating the segment between two close terms forever after the initial part. Such arbitrarily late pairs exist by compactness. The one jump can be made arbitrarily small. The resulting graphs converge to $`g_x`$ on smaller disks by the finite-update description, uniformly also in the parameter. For a periodic tail the bounded trajectory with $`w`$ initially prescribed is asymptotic to the unique periodic trajectory for that tail. To check this, solve the same contraction with periodic boundary conditions. At site $`i`$ well inside the tail the first $`k`$ updates with identical centered initial guesses agree with those for the periodic string whenever $`k`$ is smaller than the distance from the initial end of the tail. The errors after $`k`$ updates are $`O((3/4)^k)`$, giving convergence in forward time. The periodic orbit is a saddle for the invertible perturbed map. The derivative preserves an expanding horizontal cone, and the determinants are uniformly small by proximity to $`(P(z),0)`$ on the orbit. Thus the graphs for these eventually periodic sequences lie in stable manifolds of saddles of the original diffeomorphism. They vary holomorphically on the entire small parameter disk.

## 4. The fold hitting the graphs

There are at least three distinct points of $`E`$ at which every neighborhood intersects $`E`$ in dimension greater than $`2-\eta`$. Indeed remove the countable union of basic open sets in which that dimension is at most $`2-\eta`$. Their continuations $`x(c)`$ are disjoint. The critical iterates $`P_c^n(0)`$ are not normal on any neighborhood of $`c_0`$, by the boundary characterization of $`M`$. Directly, they are bounded at $`c_0`$ and tend to infinity on an open part of every such disk, precluding a normal subsequence on the disk. Montel with the three moving targets therefore gives a label $`x_*`$ among these three, an integer $`m_0\ge1`$, and a $`c_1`$ arbitrarily close to $`c_0`$ with

```math
P_{c_1}^{m_0}(0)=x_*(c_1).
```

The equation is isolated in $`c`$ since on the connected disk about $`c_0`$ it fails at escaping parameters. The critical point cannot be periodic at $`c_1`$ since its tail lies on an expanding set (the block expansion persists). Thus the map $`z\mapsto P_{c_1}^{m_0}(z)`$ has precisely a quadratic critical point at zero.

We describe a horizontal piece of unstable manifold near zero for the finite maps $`R_{N,c}`$. At $`c_1`$ choose a repelling periodic point of the polynomial. Its local expanding disk has a regular preimage of zero in it, meaning a point mapping to zero under a finite iterate with nonzero derivative. Indeed the backward orbit of the nonexceptional point zero is dense in the Julia set, and no backward path can encounter zero earlier by nonperiodicity. The repelling cycle gives a saddle for the perturbed return. On a small disk its local unstable curve is a horizontal graph converging to $`w=0`$ as $`N`$ tends to infinity. For detail, the return around the cycle is close to $`(P_c^b,0)`$ for its period $`b`$. On a sufficiently small disk about the moving repeller the horizontal inverse branch contracts into a smaller disk. Map a small-slope graph forward, solving the first coordinate by that branch and restricting to the original disk. The vertical output and its derivatives are small and the first coordinate has small vertical derivative, so the graph transform contracts in sup norm and maps bounded small-slope graphs into themselves. The fixed graph has contracting backward dynamics there. Its finite forward extension at the regular preimage, by the implicit function theorem, gives the asserted graph $`w=h_{N,c}(z)`$ near zero for all nearby parameters. The finitely many orbit neighborhoods can all be fixed before taking $`N`$ large.

Write

```math
(Z(c,z),W(c,z))=R_{N,c}^{m_0}(z,h_{N,c}(z)),
 \quad L_x(c,z)=Z(c,z)-g_x(c,W(c,z)).
```

For $`x`$ near $`x_*`$ and $`c`$ near $`c_1`$, the latter function tends, as $`N`$ grows, to $`P_c^{m_0}(z)-x(c)`$, with derivatives. Solve $`\partial_z L_x=0`$ near zero for $`z_x(c)`$, and put $`T_x(c)=L_x(c,z_x(c))`$. Existence, uniqueness and uniform bounds on smaller disks follow from the nonzero limiting second derivative. The limiting critical value for $`x_*`$ has an isolated zero at $`c_1`$. Fix a small closed parameter disk $`D`$ around this point on whose boundary it does not vanish. By Rouché and uniform convergence, for all large $`N`$ and all labels sufficiently close to $`x_*`$, $`T_x`$ has at least one zero in $`D`$ and no boundary zeros. The functions are uniformly bounded with bounded parameter derivatives there, using slightly larger domains.

Every such zero lies in the bifurcation locus in the original family. For an eventually periodic approximating graph from Section 3 the zero represents a tangency between the horizontal piece after iteration and a saddle stable manifold. It has order exactly two, since the critical point is simple and the parametrized image is immersed for every finite $`N`$. It is nonpersistent because the critical value has isolated zeros. Weak stability forces persistence of homoclinic and heteroclinic contacts [DL, Corollary 3.6], excluding stability even on the slice. For a general label use the eventually periodic approximations and convergence of their critical values. Every isolated zero is approximated by their zeros, so closedness of the bifurcation locus suffices.

## 5. Dimension and slicing

Compare $`T_x`$ and $`T_y`$ at the **same** $`c`$. By (5) and its derivative upper estimate, the critical locations satisfy

```math
|z_x-z_y|\le C |x-y|^{1-\eta}.
```

Indeed the first derivatives of the defining functions differ by this bound and each has a uniformly simple zero on the chosen small disk, with a uniform inverse bound there. By evaluating the difference of $`L_x,L_y`$ at $`z_x`$, then using the quadratic Taylor remainder for $`L_y`$ at its critical point, we obtain

```math
|T_x(c)-T_y(c)|\ge C^{-1}|x-y|^{1+\eta}-C |x-y|^{2-2\eta}
 \ge c_* |x-y|^{1+\eta}.
```

Shrink the label neighborhood to get the last inequality. The power $`2-2\eta`$ is strictly larger than $`1+\eta`$. In particular this estimate accounts for the displacement of the tangency along the folded curve.

For any choices of roots $`c_x,c_y`$ in $`D`$, the derivative bound in $`c`$ gives

```math
|c_x-c_y|\ge c_{**}|x-y|^{1+\eta}.
```

Thus on the union of roots the inverse assignment to labels is well-defined and Hölder of exponent $`1/(1+\eta)`$. No single-valued choice of a root as a function of a label is necessary. The Hausdorff dimension on that parameter slice is at least

```math
\frac{2-\eta}{1+\eta}.
```

For each fixed sufficiently large $`N`$, (3) changes parameter by a local biholomorphism and preserves this dimension. The procedure can be performed in any neighborhood of the unfolding and for arbitrarily small $`\eta`$. It gives slice dimension 2.

Finally take local coefficient coordinates with one transverse direction and $`m-1`$ other complex parameters. A quadratic contact with nonzero transverse speed continues as such at a nearby transverse value for **every** choice in a small open ball of the other parameters, by the implicit function theorem for the critical value. On every corresponding parallel complex line the preceding proof gives dimension 2 in the given neighborhood. The slicing inequality then gives dimension at least $`2m`$. Explicitly, if dimension were smaller, choose $`s`$ strictly between it and $`2m`$ with $`s>2m-2`$. Cover by balls of radii tending uniformly to zero with sums of $`s`$-powers tending to zero. Integrating the sums of $`(s-2m+2)`$-powers over the intersecting slices costs at most a constant times those original sums, by the projected volumes. A subsequence gives zero measure in exponent $`s-2m+2<2`$ on almost every slice, impossible on the indicated open ball.

Section 1 puts such an unfolding in every neighborhood of the original bifurcation. This proves the claimed full local dimension.

## References

* [PC-13466] Q. Qian, [Continuation of homoclinic intersections in a bounded stable region](https://github.com/QingyunQian/OpenProblemHunter/blob/4feb4f5ea951084fee13cd5caedf5c3f9abb9770/problems/PC-013466-solution/proof.md), companion proof used in Section 1.
* [PC-8384] Q. Qian, [Local passage estimate](https://github.com/QingyunQian/OpenProblemHunter/blob/abd709f041d00ca3de57680039e964cb71c8e8ab/problems/PC-008384-solution/proof.md), Section 1.
* [S] M. Shishikura, [The Hausdorff dimension of the boundary of the Mandelbrot set and Julia sets](https://arxiv.org/abs/math/9201282), Section 1 proof of Theorem B and the dimension-transfer approach of Theorem 1.
* [FM] S. Friedland and J. Milnor, [Dynamical properties of plane polynomial automorphisms](https://deserti.perso.math.cnrs.fr/biblio/FriedlandMilnor_dynamicalpropertiesofplanepolynomialautomorphisms.pdf), Sections 2–3.
* [BHI] G. Buzzard, S. Hruska and Yu. Ilyashenko, [Kupka–Smale theorem for polynomial automorphisms of C² and persistence of heteroclinic intersections](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf), Theorem 1.1.
* [D] R. Dujardin, [Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160), Corollary A.2 and the discussion of full components.
* [DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of C²](https://arxiv.org/abs/1305.2898), Theorem 3.2 and Corollary 3.6.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

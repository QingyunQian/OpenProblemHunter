# Finite subtraction and a failed spacelike trace test

The answer is negative. The example below has a unique fourth normal jet, satisfies all ten initial equations, and has a twice continuously differentiable remainder in a flat trial spacetime. The obstruction to order 2 occurs already between *distinct* points of the initial surface.

## Surface data and equations

Take signature $`(-+++)`$, mass $`1`$, curvature coupling $`\xi=1`$ and Klein–Gordon operator $`\Box-1-\xi R`$. Fix conventional conserved Hadamard point splitting with zero Minkowski vacuum stress. The remaining finite curvature coefficients can be fixed arbitrarily. Use $`\mathbb R^3`$ with its Euclidean metric, first through third normal derivatives zero, and try fourth derivative zero. Generate all four Cauchy kernels by restriction and normal differentiation of the Minkowski vacuum two-point function plus


```math
S(X,X')=\sum_{j\ge1}w_j\cos(\omega_j(t-t'))
\sum_{i=1}^3\cos(k_j(x_i-x_i'))+A^2\sin t\sin t',
\quad
k_j=2^j,\quad w_j=k_j^{-9/4},\quad \omega_j^2=1+k_j^2 .
```


These are symmetric positive additions. The traveling-wave products expand into positive cosine and sine covariances, and the last term has rank one. Each solves the flat equation in both slots. Adding such classical Gaussian noise preserves positivity and the commutator and defines quasifree data. Since $`\sum_j w_j k_j^2<\infty`$, the added kernel is $`C^2`$ by absolute uniform convergence through order two. The trial metric is used only to generate the initial data and evaluate the initial equations.

In flat space the stress change equals the canonical stress plus $`\xi(\eta_{\mu\nu}\Box-\partial_\mu\partial_\nu)\langle\phi^2\rangle`$ for this noise. The stationary part has zero flux and isotropic stress


```math
\rho_*=\sum_j 3w_j\omega_j^2,\qquad p_*=\sum_j w_j k_j^2 ,
```


by differentiating the cosines. Its improvement vanishes since its diagonal is constant. At zero time the homogeneous mode contributes $`\rho_0=A^2/2`$ and $`p_0=A^2/2-2\xi A^2=-3A^2/2`$. Fix $`A^2=\rho_*+p_*`$. Thus $`p=-\rho`$ on the surface. With $`G>0`$ and the fixed cosmological constant $`\Lambda=-8\pi G(\rho_*+A^2/2)`$ one has $`G_{\mu\nu}+\Lambda g_{\mu\nu}=8\pi G\langle T_{\mu\nu}\rangle`$ there. These are admissible parameter choices for a counterexample to sufficiency.

## Why a different fourth derivative is unavailable

We give the local check since mere compatibility with *some* fourth derivative could leave a uniqueness loophole. At a surface point let $`F_{ij}`$ be a proposed fourth derivative in Gaussian time and $`Z=\operatorname{tr} F`$. Compare the Hadamard logarithmic coefficient $`V=V_0+\sigma V_1+\cdots`$ to its flat value, where $`\sigma`$ is half the squared geodesic distance and the singular part is proportional to $`U/\sigma+V\log|\sigma|`$. Only the quadratic variation of $`V`$ can affect the logarithmic divergence of the split stress. It depends on the perturbation $`h_{ij}-\delta_{ij}=F_{ij}t^4/24`$ at this order. Spatial derivatives of $`F`$ and nonlinear products raise the order.

With second endpoint at zero and first at $`(t,y)`$ write $`Y=F_{ij}y_i y_j`$. The leading Ricci components are $`R_{00}=-Zt^2/4`$, $`R_{ij}=F_{ij}t^2/4`$, $`R=Zt^2/2`$. The quartic change in the square root of the van Vleck determinant is


```math
\delta U=\tfrac12\int_0^1 \lambda(1-\lambda)
\mathrm{Ric}_{\mu\nu}(\lambda X) X^\mu X^\nu\,d\lambda
=\frac{t^2(Y-Zt^2)}{160}.
```


Indeed the Jacobi matrix in a parallel frame has leading term $`\lambda I`$, and the first correction at 1 is the integral of minus its tidal matrix against $`\lambda(1-\lambda)`$. Taking the inverse square root determinant gives the indicated half-trace. Path and frame corrections multiply curvature and are higher order.

Matching the $`1/\sigma`$ and first log coefficients of the wave equation gives at the indicated degrees


```math
\delta V_0=-\frac{\Box_{\rm flat}\delta U-\xi Zt^2/2}{6}
=\frac{Y+(40\xi-7)Zt^2}{480},\qquad
\delta[V_1]=-\tfrac14\Box_{\rm flat}\delta V_0 .
```


Here brackets denote coincidence. In the first transport equation the operator $`2X\cdot\partial+2`$ acts on a quadratic polynomial, giving 6. In the second, $`\Box\sigma=4`$ at coincidence. Lower jets agree, so mass terms and variations of the transport coefficients contribute no further terms of these degrees.

Consequently at equal zero times the quadratic coefficient matrix is


```math
D=\frac{F-2(1-5\xi)Z I}{480},\qquad
\tau=\operatorname{tr}D=\frac{(\xi-1/6)Z}{16}.
```


To include both times, the quadratic change in $`V`$ is
$`(y-y')^TD(y-y')+\tau(t^2+t'^2)+2\tau tt'`$. In fact the one-slot $`t^2`$ coefficient follows from the formulas above, symmetry gives the other, and the diagonal value is $`\delta[V]=(\xi-1/6)Zt^2/4`$. There is no spatial inhomogeneity at this degree.

Applying the flat canonical stress derivatives and the improvement to this polynomial gives the spatial log coefficient


```math
-2D+2(1-4\xi)\tau I .
```


For example the mixed time derivative is $`2\tau`$, the mixed spatial matrix is $`-2D`$, and the diagonal polynomial is $`4\tau t^2`$. This computation omits only the common normalization and subtraction sign. The prescribed kernels and all their second derivatives obtained via the field equation on the surface are independent of $`F`$. Derivatives hitting the logarithm and the rational part of the parametrix produce no log coefficient. Finite local terms cannot cancel a log. Equivalently these coefficients can be computed with the finite surface Taylor subtractions of [Juárez-Aubry et al.](https://arxiv.org/pdf/2406.01498), which require only the fourth jet.

Thus finiteness requires the displayed matrix to vanish. Its trace is $`4(1-6\xi)\tau`$, so at $`\xi=1`$ first $`Z=0`$ and then $`F=0`$. The fourth derivative in our initial equations is uniquely fixed.

## The obstruction is independent of subsequent evolution

Take distinct initial points. They are spacelike separated, and there are neighborhoods of them containing no causally related pairs in a Cauchy development. Equivalently one may work in a small causally convex neighborhood with the two points on a common spacelike slice. The order-2 condition in the question implies that the spacetime two-point distribution there is locally $`H^{17/5}`$, since $`17/5<7/2`$ and the allowed relation has empty base there. Restriction to $`t=t'=0`$ gives local $`H^{12/5}`$ regularity. This codimension-two trace loses one derivative. In coordinates, Cauchy–Schwarz on the two normal Fourier variables $`\nu`$ gives the loss from

```math
\int_{\mathbb R^2}(1+|\zeta|^2+|\nu|^2)^{-17/5}\,d\nu
=\mathrm{const}\,(1+|\zeta|^2)^{-12/5}.
```

This test works in smooth charts adapted to the initial surface and uses no propagation theorem for a rough metric.

The assigned field-field kernel fails that test on every such open product. The vacuum part is smooth away from coincidence. Multiply the added equal-time part by any nonnegative nonzero smooth cutoff of compact support there. Its Fourier transform is a sum of translates of the cutoff transform, centered at $`\pm(k_j e_i,-k_j e_i)`$ with weights $`w_j/2`$. In a sufficiently small fixed ball about $`(k_j e_1,-k_j e_1)`$, the corresponding translate has modulus bounded below by a constant times $`w_j`$. All others together are $`O_N(k_j^{-N})`$ for every $`N`$, by lacunarity, summability of weights and rapid decay. The balls are disjoint for large $`j`$. The squared Sobolev norm therefore dominates a positive multiple of


```math
\sum_{j\gg1} k_j^{24/5} w_j^2=\sum_{j\gg1}2^{3j/10}=\infty .
```


This contradicts the necessary trace regularity in any development. The data were required to give a finite initial stress, with no independent global off-diagonal Sobolev assumption. Strengthening the input to enforce such regularity would define a different sufficiency problem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

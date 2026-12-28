# Stagewise normal-jet compatibility and a delayed conformal trace constraint

The trial-jet subtraction is a rejection test conditional on existence of the indicated limits. The b = 0 example leaves c undetected through stage m because the relevant lower derivatives vanish. At stage m+2 the scalar curvature term sees the trace of jet m+4. Its equation −3c = 0 eliminates the nonzero choice. This is delayed determination in the example, with no pair of distinct formal solutions.

Use Gaussian time, signature $`(-+++)`$, and $`P=\Box-M^2-\xi R`$. The question concerns the **formal surface stages**. In particular all lower jets are held fixed when testing the next one. Work with the ordinary conserved point splitting and finite curvature ambiguities of [Eqs. (6)–(11) and Conjecture 1](https://arxiv.org/pdf/2406.01498). Put finite curvature terms on the stress side of $`G_{ab}+\Lambda g_{ab}=8\pi G T_{ab}`$, with $`G\ne0`$.

At every stage $`m\ge0`$ there is the following test.

* If $`\xi\ne 1/6`$, the logarithmic coefficient in a trial subtraction fixes the **entire** $`(m+4)`$-th normal jet. The remaining finite limits and all equations must still be tested.
* If $`\xi=1/6`$, it fixes the trace-free part. The trace equation then determines the missing scalar exactly when a single prescription-dependent number $`b`$ defined below is nonzero. With $`b=0`$ the trace is free at that stage whenever there is any solution. This is a real degeneracy even with honest Hadamard data.

Thus unqualified stage-by-stage uniqueness is false. We give the compatibility algorithm and explain why it is exhaustive at the stated level. It is not an existence theorem for a spacetime solving the equations in a neighborhood.

## How the highest jet enters

For clarity, take the coincidence limit from within the surface after taking the indicated derivatives in both arguments. Identify free indices by a common local orthonormal frame on the slices, equivalently use smooth local components on the regularized kernels before contraction. For regular Hadamard remainders this gives the usual covariant coincidence tensor. This also specifies the split convention when testing initial kernels of lesser regularity. All needed distributional restrictions and pointwise limits must exist in the chosen surface prescription.

Use a trial highest jet, for example zero. In a surface-orthonormal Gaussian chart at a point write $`F`$ for an increment in that jet of the spatial metric and $`Z=\operatorname{tr}F`$. The variation starts as


```math
\delta h_{ij}=F_{ij}\frac{t^{m+4}}{(m+4)!}
```


up to higher total degree in local coordinates. To compute the split state term use the field equation in each argument to replace two or more normal derivatives recursively by the four prescribed kernels and their spatial derivatives. The state part is unchanged by $`F`$. Indeed derivatives through $`m+2`$ require at most $`m`$ derivatives of the curvature coupling, and the differentiated split stress coefficients also use at most $`m+2`$ metric jets. This procedure includes the differentiation of the lower-jet terms. It is essential to apply the same number of derivatives to the singular subtraction.

Write the singular subtraction on spacelike pairs as

```math
\frac1{8\pi^2}\left(\frac U\sigma+ V\log(|\sigma|/\ell^2)\right)
```

with $`\sigma`$ half the squared geodesic distance, $`U`$ the square root of the van Vleck determinant and $`V=\sum V_j\sigma^j`$ understood as a local asymptotic series. A different normalization of the two-point function scales the trial log test correspondingly.

Here is the degree argument for reducing **all** stages to one computation. Dilate both endpoints about the chosen point by a common factor $`\lambda`$ and divide the pulled-back metric by $`\lambda^2`$. In scaled coordinates the metric difference starts in order $`\lambda^{m+4}`$ with the polynomial above in the scaled time, and the common background is flat to order zero. The mass appears as $`\lambda M`$. The world function scales with the extra factor $`\lambda^2`$, $`U`$ has weight zero, and $`V_j`$ has weight $`-2-2j`$. These weights follow successively from the geodesic equation, the van Vleck determinant and the transport equations obtained by matching powers of $`\sigma`$ in $`P`$ applied to the subtraction. Thus the leading varying part of the singular kernel is of order $`\lambda^{m+2}`$ with at most one logarithm. It is the **flat linearization at zero mass**. Terms involving lower metric derivatives or another metric variation gain positive powers of $`\lambda`$.

More explicitly, one can truncate after $`2j>m+2`$ since further smooth coefficients times $`\sigma^j\log|\sigma|`$ vanish after at most $`m+2`$ differentiations in the coincidence limit. On compact sets of scaled spacelike-separated pairs the geodesic and finite transport equations depend smoothly on the scaled metric and endpoints. The Taylor remainder after the leading variation is $`O(\lambda^{m+3}(1+|\log\lambda|))`$ there including scaled endpoint derivatives through $`m+2`$, for smooth trial extensions. It suffices to use a polynomial extension in time with arbitrary smooth higher jets. Scaling back gives a vanishing error after differentiation. In particular there is no need to assume convergence of the infinite Hadamard series.

At leading order the $`m`$ common-time derivatives act on the flat linearization by translation of the perturbation. Translating both endpoints by $`q`$ is exactly replacing $`t^{m+4}`$ by $`(t+q)^{m+4}`$ in that linearization, by translation covariance of the flat transport problems. Taking $`m`$ derivatives at zero leaves $`F t^4/24`$. A derivative falling on a smooth lower-order multiplier instead loses a power and gives zero in this variation. The same translation argument holds for the local curvature terms. Thus the entire finite or divergent effect of $`F`$ is the one at stage zero with a flat lower jet. It is linear and can depend on the direction of splitting in its finite part. This argument concerns increments, so it does not discard any lower-jet terms in the actual trial test.

## Logarithmic coefficient

Take second endpoint zero and first $`(t,y)`$ and set $`Y=F_{ij}y_i y_j`$. For the quartic perturbation the leading Ricci components are $`R_{00}=-Zt^2/4`$, $`R_{ij}=F_{ij}t^2/4`$, $`R=Zt^2/2`$. Solving the linearized Jacobi equation along the straight segment gives


```math
\delta U=\frac12\int_0^1 l(1-l)\mathrm{Ric}_{ab}(lX)X^aX^b\,dl
=\frac{t^2(Y-Zt^2)}{160}.
```


The weight is the product of the unperturbed Jacobi field factor $`l`$ and the Green kernel $`1-l`$ at the endpoint, with half-trace from the inverse square root determinant. The first two transport equations at the required homogeneous degrees give


```math
\delta V_0=-\frac{\Box_{\rm flat}\delta U-\xi Zt^2/2}{6}
=\frac{Y+(40\xi-7)Zt^2}{480},
\qquad
\delta[V_1]=-\tfrac14\Box_{\rm flat}\delta V_0 .
```


Indeed the $`1/\sigma`$ equation applies $`2X\cdot\partial+2`$ to the quadratic variation of $`V_0`$, and the constant log equation uses $`\Box\sigma=4`$ at coincidence. Brackets denote coincidence. Hence the spatial quadratic variation of $`V`$ is given by


```math
S=\frac{F-2(1-5\xi)Z I}{480},\qquad
\tau=\operatorname{tr}S=\frac{\xi-1/6}{16} Z .
```


Including both endpoints, the polynomial is $`(y-y')^TS(y-y')+\tau(t^2+t'^2)+2\tau tt'`$. This follows from the one-slot formula, spatial translation invariance, symmetry and $`\delta[V]=(\xi-1/6)Zt^2/4`$ on the diagonal. The canonical spatial stress derivatives give $`-2S+2\tau I`$ and the improvement $`\xi(\eta_{ij}\Box-\partial_i\partial_j)`$ applied to the diagonal gives $`-8\xi\tau I`$. Equivalently use the split operator in Eq. (9) of the cited paper. Up to the common subtraction factor $`-1/(8\pi^2)`$ the spatial change multiplying $`\log(|\sigma|/\ell^2)`$ in the stress is therefore $`J(F)`$, where


```math
J=-2S+2(1-4\xi)\tau I,\qquad
J^{\rm TF}=-F^{\rm TF}/240,\qquad
\operatorname{tr}J=-\frac{(6\xi-1)^2}{24} Z .
```


Derivatives of the log itself, and the rational term, only affect finite parts of the increment. The log of the separation has the same leading normalization for the two metrics.

## The remaining scalar and the exceptional prescription

For conformal coupling there is a simple operational way to get the **whole** pure-trace response, including all finite terms. By the degree argument use a massless conformal probe on the flat-spatial FLRW metric


```math
g=-dt^2+a^2(t)\,d\boldsymbol x^2,\qquad
a^2=1+ Z t^4/72
```


near zero, smoothly extended positively. Use the conformal vacuum, obtained by replacing the Minkowski times by $`\eta=\int dt/a`$ and multiplying the kernel by $`1/(a(t)a(t'))`$. This follows directly from conformal covariance of the massless equation and is Hadamard by the conformal light-cone singularity with the standard positive-frequency orientation. All four surface kernels equal the Minkowski ones since $`a(0)=1`$ and $`a'(0)=0`$. Consequently the split stress change has a finite, direction-independent limit for every pure-trace increment. This one probe computes that universal increment also for a massive field with $`\xi=1/6`$, since lower-weight mass terms dropped out of its linearization. Keep the same numerical coefficients of the curvature terms.

The probe has no flux. Its energy-density change at zero also vanishes. To see this, the stress difference is zero at any time when the geometry agrees with Minkowski on an initial interval with Minkowski normalization. Choose the probe scale factor equal to 1 before a compact transition. More directly, the conformal-vacuum stress minus the flat constant is local in $`a`$ and its derivatives through order four by expansion of the explicit kernel. In the conservation law

```math
\partial_t\rho+3(\dot a/a)(\rho+p)=0
```

the fifth derivative $`a^{(5)}`$ is arbitrary and appears only in $`\partial_t\rho`$. Thus $`\rho`$ is independent of $`a^{(4)}`$. At our slice the lower jets are exactly flat.

Define $`b`$ as the change of the spatial **trace** of the renormalized stress in this probe for $`Z=1`$ relative to Minkowski. This is a number fixed by the prescription and can be computed by the single finite subtraction just described. The pure-trace increment adds $`bZ I/3`$ to the spatial stress and zero to the other components. In particular a prescription with $`b=0`$ exists. Adding a multiple of the allowed conserved curvature tensor

```math
2\nabla_a\nabla_b R-2g_{ab}\Box R-2R R_{ab}+\tfrac12g_{ab}R^2
```

changes the trace by that multiple times $`-6\Box R=6Z`$ at the probe surface. The finite coefficient can be fixed **once** to cancel $`b`$ at all stages.

## Necessary and sufficient stage test

1. Form the trial split stress after $`m`$ normal differentiations with trial highest jet zero. Divide its spatial block by $`\log(|\sigma|/\ell^2)`$ and take the coincidence limit. Reject if it has no direction-independent limit compatible with the displayed map. If finite limits for an actual jet exist then this trial quotient must equal $`J(F)/(8\pi^2)`$, since the actual stress is the trial stress minus the singular increment plus finite terms.
2. Solve this linear equation for $`F`$ if $`\xi\ne1/6`$, or for its trace-free part if $`\xi=1/6`$. Require the inferred jets to have the needed spatial regularity. Recompute the **full** subtractions at these jets, using zero trial trace in the latter case. Reject if the required finite coincidence limits fail. This second test also catches smaller divergences, angular finite defects, and failures in the normal components. Pure trace at conformal coupling can never repair those defects by the probe argument.
3. Check all ten differentiated equations. In the conformal case only the spatial trace can still be adjusted. Set it by the scalar coefficient $`8\pi G b`$ if nonzero. If zero, the existing trace equation must hold and the highest trace remains arbitrary. The Einstein tensor and cosmological term through order $`m`$ involve no new highest jet.

Necessity follows by comparing any compatible jet with the trial one. Sufficiency for these surface equations is by substitution, since every candidate that can remove the divergence or change the finite equations has been included. This test permits the state to have no assumed asymptotic expansion beyond the required limits. It does not identify finite stress alone with the full microlocal Hadamard condition.

For a concrete failure of determination through stage m only, at **each** $`m`$, take the single prescription $`b=0`$, mass zero, $`\xi=1/6`$, zero Minkowski vacuum stress and zero cosmological constant. Give flat lower jets and Minkowski vacuum kernels. Compare Minkowski with $`a^2=1+c\,t^{m+4}/(m+4)!`$ near zero and its conformal vacuum. All surface kernels agree. All earlier equations are unchanged, and at stage $`m`$ the pure trace adds zero by the preceding argument. Any $`c`$ passes, including the normal constraints. These are smooth trial spacetimes realizing the data and the stated differentiated equations on the surface. Later equations may impose additional restrictions. Uniqueness at the claimed stage already fails.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

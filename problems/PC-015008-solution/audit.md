# PC-15008 · Analytic checks

## Normalization and quantifiers

The convention $`dd^c\log|z|=\delta_0`$ is used throughout. $`D`$ has first limit $`T`$, while $`D_2`$ has limit $`T^2/2`$. On $`D`$ the signed end height has mean positive part $`\chi/4`$ and mean absolute value $`\chi/2`$. The vector layer $`S`$ therefore has limiting mass current $`T^2/4`$. The calculated weighted value $`\chi T^2/24`$ respects $`0\le R\le\chi+o(1)`$. The factor two in the final step comes from the slope jump of $`|s|`$ at zero. The raw third limit is $`T^3/12`$.

Line incidence uses one scalar holomorphic determinant, irrespective of the lift sign. Three generic ordered line images determine one element of the projective group, so there is no additional factor from the two determinant-one lifts. The order of the generic clauses in the question follows by Fubini on input triples, output triples and paths. The result uses Haar genericity. The exceptional null set is not claimed algebraic.

### Two orders of integration

In (17) direct integration in height gives $`v_0(1-v_0)/4=t(1-t)/4`$ on **both** half-intervals. Equivalently the domain at fixed height $`x\in(-1/2,0)`$ has time interval $`-x<t<1+x`$. Thus

```math
\int_0^1 \frac{t(1-t)}{4}\,dt
=\int_{-1/2}^0 \frac{(1+2x)^2}{4}\,dx
=\frac{1}{24}.
```

The positive moments of order $`k\ge1`$ in (17a) have coefficient $`1/(4(k+1)(k+2))`$. The unweighted mass includes the atom at zero. In particular $`RS\to\chi T^2/24`$, $`R D_2\to\chi T^2/12`$, and only then does the last $`dd^c`$ yield $`T^3/12`$. The theorem uses the reciprocal normalization $`12/n^3`$. See [normalization.py](normalization.py) for exact verification of the two integrals and the first nine positive moments.

## Dependence checks

* The step ordering for the first part of a split runs from the last letter of the written word. All tail estimates are summable over lengths and require independence only inside a row.
* The locus of one incidence has zero ambient volume. Ordinary almost-sure expansion at a fixed parameter does not by itself bound the number of changes of slope there. The cutoff argument moves the divisor before using the independent segment estimates, including for the output-dependent reverse loss.
* The optional external weight in the height law is allowed to be nonclosed. Its differentiated mass has an independent bounded majorant. Its use gives the joint law of two heights against $`FG`$ before handling the scalar layer.
* The energy test on the first divisor requires controlling the angular error with **both** projective derivatives present. Pullback from the product of spheres supplies this estimate. With one energy instead, shortening a segment has small energy cost by the uniform bound on the change of its height, even at points of large derivative.
* No moving-corner product is justified by weak convergence alone. The scalar layer is smoothed at fixed width before the negative-height computation. In the last integration by parts the corner is regularized at fixed word length and the independent next pair supplies uniform logarithmic integrability.

## Degeneracies

On the zero layer a strictly negative minimum forces two peaks even if one or both occur at endpoints. The neighborhood of that valley cannot contain a third loss. This is what prevents cancellation of upper triangular entries at exponential scale. A profile touching zero without a negative interval makes no contribution. The proof also allows $`T^2`$ or $`T^3`$ to vanish identically on part or all of the family.

## Hausdorff bounds

* The two-input projection estimate uses separated inputs so two near coincidences force two separated roots of a binary quadratic. The constants need no lower bound on the discriminant of that quadratic.
* The projected densities are controlled in $`L^2`$ before differentiating on fibers. A statement only for almost every output relative to volume would otherwise say nothing about a singular projected measure.
* For each good path the two-incidence limit holds for almost every input-output pair. Choose the target probability after the path, then the two inputs. The conditional target remains random until the final scalar equation. Its tail constant can depend on the fiber.
* For circle laws the angle small-ball exponent is one. The submanifold argument for regular values is essential because Sard's theorem for ambient volume alone would not settle those choices. The two-sphere Poisson computation still takes place in the complex projective product.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

# Point-ion stripe widths in linear Debye–Hückel water above an ion-free dielectric

The contribution is the explicit stripe integral, inversion and example widths. The algebraic interface tail is known.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9945#issuecomment-8115501026) points to [Stillinger](https://doi.org/10.1063/1.1732113) for the screened point source and [Hurd](https://doi.org/10.1088/0305-4470/18/16/011) for the algebraic lateral tail.

Here is a solvable water/solid example in which the accuracy dependence of the crossover is algebraic, despite Debye screening. Take linear continuum water at 298 K with relative permittivity 78.4 and inverse screening length $\kappa=1$ per nm. A planar, ion-free dielectric solid has relative permittivity 4. One surface chemistry has fixed charge density $0.003$ C per square metre, the other is neutral. Only the charge changes, including when the stripe is widened. Insert a monovalent positive test ion with point charge at height 0.65 nm over the center of a stripe of width $2H$, infinite along the other lateral direction. A common regularization of the ion self energy is understood. The question of matching the uniform surface concerns free-energy **differences**. This is a charged-patch example, distinct from [molecular hydration effects](https://doi.org/10.1021/acsnano.5c18643).

## Solution and length criterion

Denote absolute permittivities by $\epsilon_w,\epsilon_s$, put $r=\epsilon_s/\epsilon_w$, and let $Q,\sigma,z$ be the solute charge, stripe charge per area and height. Denote by $\mu_0$ the local excess chemical potential at the neutral surface. Then
\[
 \mu_H-\mu_0=\frac{Q\sigma e^{-\kappa z}}{\epsilon_w\kappa} F(H),\qquad
 F(H)=\frac{2}{\pi}\int_0^\infty\frac{\sin pH}{p}f(p)\,dp,\quad
 f(p)=\frac{\kappa e^{-z(\sqrt{\kappa^2+p^2}-\kappa)}}{\sqrt{\kappa^2+p^2}+rp}.
\]
For a point at lateral coordinate $x$ multiply the integrand by $\cos px$. A stripe on $[a,b]$ gives the average of $F(b-x)$ and $F(x-a)$ by odd extension. These contributions add for multiple separated patches, so the same result gives the spacing dependence. For a periodic array of period $D$ and duty fraction $u$ the central factor is
$u+2\sum_{m\ge1}\sin(\pi m u) f(2\pi m/D)/(\pi m)$.

Indeed the Fourier potential falls as $\exp(-qz)$ in the water and as $\exp(|p|z)$ in the solid, $q=\sqrt{\kappa^2+p^2}$. Continuity and the jump in normal displacement give interface potential $\hat\sigma/(\epsilon_w q+\epsilon_s|p|)$. Linear insertion work is the test charge times this preexisting potential plus a reaction self energy independent of fixed patch charge. There is no factor one half on the cross term. Equivalently expand the quadratic charging functional in the two sources. At these parameters the maximum uniform surface voltage in thermal units is about 0.17.

Since $f(0)=1$, the prefactor is the full uniform shift. For tolerance $\eta$ relative to its magnitude, the width is the unique solution of $F(H)=1-\eta$, doubled. To see strict monotonicity, represent the denominator inverse as the integral over $t\ge0$ of $e^{-tq-tr|p|}$. Each Fourier kernel is then a product of a Cauchy transform and $e^{-(t+z)q}$. The latter is a positive mixture of Gaussian transforms by
\[
 e^{-b\sqrt v}=\frac b{2\sqrt\pi}\int_0^\infty s^{-3/2}e^{-b^2/(4s)-sv}ds.
\]
Thus $F$ is the mass in $[-H,H]$ of an everywhere positive normalized density. For an exterior charge density $\sigma_e(x)$ uniform in the long direction satisfying $|\sigma_e(x)|\le B|\sigma|$, the local deviation from the uniform stripe charge outside is at most $(1+B)|\sigma|$. Integrate against the positive normalized kernel there. The relative insertion error is at most $(1+B)[1-F(H)]$, sharp for exterior $-B\sigma$. Use tolerance $\eta/(1+B)$ in the neutral-exterior inversion to obtain the worst-case width.

For $r>0$, integration by parts of the cosine transform gives density $-f'(0)/(\pi x^2)+O(x^{-4})$ at large distance. All required one-sided derivatives are integrable for $z>0$. Thus
\[
 1-F(H)=\frac{2r}{\pi\kappa H}+O(H^{-3}),\qquad
 2H_\eta\sim\frac{4r}{\pi\kappa\eta}.
\]
The unscreened solid causes the cusp in lateral momentum. In the formal insulating-flux limit $r=0$ the density instead is $\kappa e^{\kappa z}K_0(\kappa\sqrt{x^2+z^2})/\pi$, exponentially decaying.

## Numbers

The uniform shift is $0.087857\,k_BT$. [Quadrature and bracketed inversion](trace/check.txt) give full widths in nm.

|solid relative permittivity|10%|1%|0.1%|
|---|---|---|---|
|0 limit|4.14|8.30|12.59|
|4|4.42|10.50|65.13|
|20|5.75|32.80|324.84|

The 1% requirement for the specified solid means within $0.000879\,k_BT$ of the charged-surface insertion value. The calculation retains the field in both media. It does not include molecular layering, ion-specific chemistry, charge regulation or nonlinear dielectric response. Those require a different kernel or a nonquadratic insertion calculation.

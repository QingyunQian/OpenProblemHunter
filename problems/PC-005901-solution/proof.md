# Two wall patches suffice for one-hole ideal MHD

**Answer.** Access to each boundary component is necessary and sufficient for the zero-projection class in PC-5901. Even two disjoint arbitrarily small relative wall neighborhoods suffice. Controls are in $`L^\infty_t C^{m-1,\alpha}_x`$, as in [Rissel, Theorem 1.2 and Problem 1.5](https://arxiv.org/pdf/2306.03712). We obtain states in $`L^\infty_t C^{m,\alpha}_x\cap C_t C^{m-1,\alpha}_x`$. Here and below Hölder spaces are up to the boundary.

Use the boundary orientation induced by the fluid and put $`J\nabla a=(-a_y,a_x)`$, $`\operatorname{curl}v=\partial_x v_2-\partial_y v_1`$. For a tangent incompressible field the stream exists globally, since the periods obstructing its definition are fluxes, and is constant on each wall. If $`H`$ is harmonic measure of the inner wall (one there, zero on the outer), $`J\nabla H`$ spans $`Z`$. Integration against it by parts shows that the projection coefficient of $`J\nabla a`$ is the inner minus outer trace of $`a`$. Normalize the outer trace to zero. Thus here **both magnetic traces vanish**.

The necessity follows by integrating the momentum equation along an untouched component. Both convective accelerations have tangential component equal to an arclength derivative of half the squared tangential speed. Hence that circulation is fixed, even with nonzero magnetic field. One can choose incompatible endpoint velocities with zero endpoint magnetic fields.

## A flushing schedule without harmonic circulation

Fix small disjoint boundary coordinate rectangles $`P_1,P_2`$ compactly contained, in the relative sense, in the actuator, one at each wall. Inside them take smaller open targets $`U_i`$ meeting the wall with relative closures in $`P_i`$. The following reference velocities have zero periods at both walls.

Take a disk $`D`$ compactly inside the fluid in $`U_1`$. For any smooth vector field $`W`$ compactly supported there solve

```math
\Delta\phi=\operatorname{div}W,\qquad \partial_n\phi=0,\qquad \int_E\phi=0,\qquad V_W=\nabla\phi-W .
```

These smooth velocities are tangent and incompressible, with curl supported inside $`D`$. They span the tangent space at every interior point outside $`\overline D`$, and the tangent line on either wall. Indeed for the mean-zero Neumann Green function, a missing nonzero direction $`e`$ at $`x`$ would imply

```math
\nabla_y\partial_{e,x}G_N(x,y)=0\quad(y\in D)
```

by testing all $`W`$. The differentiated kernel is harmonic off $`x`$ so it is constant there by unique continuation. This is impossible since the derivative at $`x`$ of the Neumann solution for a general smooth mean-zero source need not vanish. To see it, take the source to be the Laplacian of a smooth test function with zero normal derivative and nonzero directional derivative there (use boundary normal coordinates for a tangential derivative). The differentiated kernel is locally integrable also at a boundary evaluation point, by the logarithmic Neumann singularity and its reflection. Equivalently one can choose the test function harmonic near $`x`$ using a local conformal boundary chart, so the source avoids the pole.

By composing short flows, the inverse function theorem gives a neighborhood of each point on its stratum. More precisely, on the connected interior with $`\overline D`$ removed the local flow orbits are open and partition that set, hence there is only one. The same holds on each wall. Thus each point can be sent into some $`U_i`$, taking the identity for points there already. An interior ball in $`U_1`$ away from $`\overline D`$ can also be carried into $`U_2`$ after shrinking the ball.

Implement each finite word of flows by smooth scalar time bumps of specified integrals times the generating fields, one at a time, with a positive **rest interval** at arrival. Append the reverse word with opposite signs. Each excursion has identity end map. Choose a finite set of excursions by compactness, shrinking the starting neighborhoods so that their closures land strictly inside the chosen targets. Concatenate them. Write $`V`$ for the resulting time-dependent velocity and $`\Phi_t`$ for its flow. At the selected rests every initial label, at least once, lies in a target with a uniform margin. This holds also for all flows uniformly close to $`\Phi_t`$. The reference solves Euler with force $`F_0`$ supported inside $`D`$: if $`V=\nabla\varphi-W(t)`$, use $`p_0=-\partial_t\varphi-|V|^2/2`$ and take the residual. All time intervals here can be fixed in advance.

## Smooth reference and small data

We record the finite-time stability fact used below, including the regularity argument since a loss of a derivative in the magnetic field would matter. With forcing $`(F_0,0)`$ and data close to $`(V,0)`$ at any starting time, the solution stays close in the bounded spatial $`C^{m,\alpha}`$ norm on the remaining fixed schedule. The bound is a constant times the initial difference for sufficiently small difference.

Indeed set $`z^\pm=u\pm B`$. Reconstruct each tangent solenoidal field from its curl and inner circulation. The inverse is bounded from $`C^{k-1,\alpha}\times\mathbb R`$ to $`C^{k,\alpha}`$ for $`k\ge1`$, by a Dirichlet stream solve followed by a multiple of $`J\nabla H`$ (its inner circulation is nonzero). For $`a=z^\mp,b=z^\pm`$ use

```math
(\partial_t+a\cdot\nabla)\operatorname{curl}b=\operatorname{curl} F_0-
\sum_j(\partial_1 a_j\partial_j b_2-\partial_2 a_j\partial_j b_1),
\quad
\frac{d}{dt}\oint_{\rm in} b\cdot dx=\oint_{\rm in}(F_0-a\cdot\nabla b)\cdot dx .
```

These equations suffice. The two residuals are gradients by curl and period. Their difference is tangent and divergence-free since the commutator of tangent solenoidal fields is so. A Neumann harmonic gradient vanishes, giving the same pressure.

For detail, freeze both fields on the right and the transporting velocity at the previous iterate, evolve the scalar and circulation from the prescribed initial values, then reconstruct. On a ball of radius $`M`$ in spatial $`C^{m,\alpha}`$ the transport bound in $`C^{k,\alpha}`$ for $`k=m-1,m-2`$ is the initial norm plus integrated source norm, times $`\exp(C_M t)`$ (differentiate along the flow and use the Lipschitz bound of the inverse flow for the Hölder seminorm). The sources are bounded on the ball. This gives a common bound on short intervals by taking $`M`$ sufficiently large compared with the reconstructed data bound and the interval sufficiently short. Differences with zero initial data contract in the supremum-in-time $`C^{m-1,\alpha}`$ norm on a shorter interval: the additional transport source is the velocity difference times one derivative of the previous curl, bounded in $`C^{m-2,\alpha}`$ by the common bound times the difference norm. The circulation integral has the same Lipschitz estimate. Passing to the limit retains the full bound by compactness and lower semicontinuity. The equations give bounded time derivatives in $`C^{m-1,\alpha}`$ for the fields. For comparison to the smooth reference one can now estimate at **full** order since the extra differentiated curl is that of $`V`$. While the difference stays bounded by one, Gronwall gives the asserted estimate and the short-interval construction continues it across the schedule. This can equally be applied on finitely many intervals of common length using the local bound there.

## Magnetic erasure

Follow this MHD evolution between rests. At each designated rest solve the same equations from the current data over the whole rest, denoting this auxiliary solution by $`(u,\widetilde B=J\nabla\widetilde a,p)`$. The normalized magnetic stream satisfies $`D_u\widetilde a=0`$, where $`D_u=\partial_t+u\cdot\nabla`$. Indeed $`J\nabla D_u a`$ is the induction operator on $`J\nabla a`$, and the wall normalization fixes the additive constant. Choose a smooth cutoff $`\chi`$ supported in $`P_i`$ equal to one on a neighborhood of $`\overline U_i`$, and a smooth ramp $`\rho`$ from zero to one constant near the endpoints. Keep **exactly this auxiliary velocity and pressure**, but during the rest set

```math
a=(1-\rho\chi)\widetilde a,\qquad B=J\nabla a,\qquad
G=J\nabla[-(\rho'\chi+\rho u\cdot\nabla\chi)\widetilde a],
```


```math
F=F_0+(\widetilde B\cdot\nabla)\widetilde B-(B\cdot\nabla)B .
```

Direct substitution verifies both equations. The extra controls are supported in $`P_i`$ and the scalar for $`G`$ vanishes on both walls. The stream has one more spatial derivative than the magnetic field. Thus these replacements are bounded in the state norm and the controls have the required $`m-1`$ derivatives with exponent $`\alpha`$. The auxiliary field is discarded at the end of the rest. Restart with the **modified** field.

There are only finitely many such bounded replacements, so small enough initial data ensure existence and velocity closeness for the entire schedule. In particular the actual particle flow has the target property, by the ordinary flow difference estimate. Along each actual trajectory the stream at the end equals its initial value times the product of $`1-\chi`$ evaluated at the successive rest endpoints. Each label has a zero factor. Hence $`a=B=0`$ everywhere. This step uses no transport estimate for a passive vector in a prescribed rough velocity.

## Euler cleanup with disjoint patches

Keep $`B=0`$. Run a fresh copy of the reference schedule, writing $`u=V+v`$, $`\Omega=\operatorname{curl}V`$, $`w=\operatorname{curl}v`$. We will prescribe

```math
D_u w=f_1+f_2,\qquad
\dot\gamma=\int_E f_{\rm in},\qquad
\gamma=\oint_{\rm in}v\cdot dx ,
```

where $`f_i`$ is supported in $`P_i`$ and the subscript in selects the patch on the inner wall. Then $`\operatorname{curl}`$ of the desired force is

```math
\operatorname{curl}F_0+v\cdot\nabla\Omega+f_1+f_2 .
```

The middle term is supported in $`D`$ and integrates to zero. Any such extra scalar curl $`g`$ in one patch, supported away from its three artificial sides, is realized there by a force one-form. In oriented coordinates $`(s,r)`$ with $`r`$ inward, write $`g\,dA=b(s,r)\,ds\wedge dr`$ and take

```math
\left(\int_r^{r_{\max}} b(s,\eta)\,d\eta\right) ds .
```

Extend by zero at the artificial sides. Its circulation along that wall is $`\int_E g`$ by Stokes. Thus the prescription matches the full velocity equation by curl and inner period, since the wall integral of the convective acceleration vanishes. The force is $`C^{m-1,\alpha}`$ in space for curls of that class.

Here is the precise transport construction. Let $`X_t`$ be the actual flow starting at this Euler stage. In label space set

```math
w(t,X_t(\xi))=w_0(\xi)\prod_j (1-\rho_j(t)\eta_j(\xi)).
```

For rest $`j`$ take a smooth cutoff $`\eta_j`$ in the starting neighborhood carried into its patch by the reference, with the sets where $`\eta_j=1`$ covering the closed fluid. Each ramp rises only during its rest. The label time derivative, composed with $`X_t^{-1}`$, defines $`f_i`$ in that patch. Its integral is the integral in label coordinates, so $`\gamma(t)`$ is determined in advance by the above ODE. The final residual curl is zero.

For clarity, these Lagrangian prescriptions are solvable for small initial norm. For a given bounded divergence-free tangent iterate $`v`$, form the flow of $`V+v`$, compose the prescribed label function with its inverse, and reconstruct the new $`v`$ from that curl and the prescribed period. On a unit ball in $`L^\infty_t C^{m,\alpha}`$ the forward and inverse flows have uniform $`C^{m,\alpha}`$ bounds on the fixed interval by the differentiated flow equations. The new field is bounded there by $`C(\|w_0\|_{m-1,\alpha}+|\gamma(0)|)`$. In the uniform norm two inverse flows differ by at most a constant times the velocity difference on this interval by backward Gronwall. The label functions have small Lipschitz norm, and curl inversion maps the uniform norm boundedly to the uniform velocity norm (Dirichlet $`W^{2,p}`$ with $`p>2`$, then period adjustment). This is a contraction for small data. Uniform convergence preserves the spatial bounds and the prescribed transport identities. Closeness of the resulting flow ensures all differentiated cutoffs really stay in their assigned patches. This also proves existence for the following last operation.

One harmonic circulation $`\gamma_*`$ may remain. Use a final reference excursion carrying an interior ball of the **inner** patch into the outer patch, with a rest before departure and one at arrival. On labels take a smooth bump $`b`$ of integral one in that ball. Prescribe

```math
w(t,X_t(\xi))=-\gamma_* b(\xi)(\rho_{\rm start}(t)-\rho_{\rm arrival}(t)),
\qquad
\gamma(t)=\gamma_*(1-\rho_{\rm start}(t)).
```

The first derivative packet has integral $`-\gamma_*`$ over the initial ramp in spacetime, the second $`+\gamma_*`$ at the other wall. There is no need to connect the patches inside the actuator. At the end both curl and inner period vanish, and $`V`$ is zero. This gives rest. Throughout, the pressure follows by integrating the gradient residual, with zero spatial mean. The transport equations and reconstruction give the stated time regularity of the fields. Switches of the forces at finitely many times are harmless.

## Arbitrary endpoints and time

For a fixed reference duration $`S`$, start with the data multiplied by $`\epsilon>0`$. The construction takes these small data to zero. Evaluating at time $`t/\epsilon`$ and dividing the fields by $`\epsilon`$ and pressure and controls by $`\epsilon^2`$ takes the original data to zero in time $`\epsilon S`$. For the target apply the construction to the negatives of both target fields, then reverse time and negate both fields. Pressure and controls are simply time reversed. Insert a zero interval to fill any prescribed positive time. The proof uses the common **zero** wall trace at magnetic erasure and does not address unequal wall constants.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

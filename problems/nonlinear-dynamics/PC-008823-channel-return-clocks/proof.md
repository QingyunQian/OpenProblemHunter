# Separating slow action return from transverse trapping

**Partial result.** Projection and gap counts distinguish the practical obstruction to a specified finite-time return. At coupling 0.01 the 579 expanding survivors at 25,000 steps in the localized experiment all had transverse access and an axial gap of at least half the horizon. Geometric entrance flux to the transverse target per unit axial action is constant. This does not determine transport across an intrinsic barrier or the escape tail of a near-regular neighborhood.

## Which step keeps a trajectory from returning?

There is no target-independent allocation of the return tail to Arnold diffusion. In a channel the slow action matters directly when reaching an accessible exit requires visiting another part of the channel. Even a trajectory that wanders a long way can instead be waiting to cross a transverse barrier. I give an exact way to count the corresponding access events, a quantitative flux criterion under additional dynamical assumptions, and return measurements in which changing only access to the slow action changes the leading obstruction. The latter also show how to avoid counting ordinary wandering in a connected chaotic region as trapping near a regular torus.

### Return clocks without a diffusion approximation

Let a return require both a transverse condition \(X\) (e.g. access to the outer sea) and a longitudinal condition \(Y\) (position along the channel at which a passage is available). In the simplest geometry the target is \(X\cap Y\). On the same orbit record the six quantities
\[
 T=\inf\{j>0:X_jY_j=1\},\quad T_X,\quad T_Y,\quad
 N_X(n),\quad N_Y(n),\quad G_Y(n),
\]
where the single-condition return times are defined separately, \(N\)'s count visits in steps 1 through \(n\), and \(G_Y\) is the longest uninterrupted gap without \(Y\) in that interval, including censored ends. Use indicator notation for the conditions. The survival probability is exactly
\[
 P(T>n)=P(T_X>n)+P(T_Y>n)-P(T_X>n,T_Y>n)
       +P(T>n,T_X\le n,T_Y\le n).
\]
The last term is essential. Both conditions can have been met at different times. If \(t_1,t_2,\ldots\) are the successive \(Y\)-visits, then \(T=t_K\) with \(K\) the first \(Y\)-visit carrying \(X\). In particular
\[
 T\wedge n=\sum_{j\le T\wedge n}(1-Y_j)+\sum_{j\le T\wedge n}Y_j .
\]
The first term is time without even an axial opportunity, the second time at opportunities, including the successful one if present. This also works with a variable opportunity set \(Y\) defined by a local escape channel, provided every exit requires \(Y\). Record \(X\) independently, since both obstructions can operate at once.

A useful sufficient test for a longitudinally controlled tail is that, conditional on survival, \(G_Y(n)/n\) is close to one while there are many transverse opportunities. Inserting a longitudinally unrestricted target on the identical orbit then gives much earlier return. Formally if \(N_X(n)\ge c n\) and \(G_Y(n)\ge(1-\delta)n\) with \(c>\delta\), there are at least \((c-\delta)n\) transverse opportunities *inside* that gap. If this event has probability \(1-o(1)\) given survival, it explains the leading survival mass. A distinct sufficient test is \(P(T_X>n\mid T>n)\to1\) with \(Y\) frequently accessible. Even instantaneous longitudinal access cannot remove that tail without changing the dynamics. To attribute it to trapping near a regular structure, check long unbroken residence in a thin resonance neighborhood. Waiting outside the target alone is insufficient. If both tests fail there may be a genuine synchronization or several-stage problem. There is no need to impose independent waiting times or force a binary classification.

### Connection with action drift and partial barriers

For a necessary action displacement \(\ell\) and bounded per-step action change \(v\), transport needs at least \(\ell/v\) iterates. In an unbiased diffusive layer with effective coefficient \(D_\parallel\), reflecting at 0 and absorbing at \(\ell\), solving \(D_\parallel u''=-1,\ u'(0)=u(\ell)=0\) gives mean first passage \(\ell^2/(2D_\parallel)\) from 0. This estimate requires actual normal diffusion. A separate transverse time is the accessible chaotic volume divided by turnstile flux when the visited region equilibrates between attempts. A spatially averaged flux is unjustified if action exploration takes longer than local escape.

More precisely in a reversible, Markov, coarse-grained channel description with local exit hazard \(h(s)\) and invariant density \(w(s)\), the survival generator is
\[
 {\cal L}f=w^{-1}(w D_\parallel f')'-h f .
\]
On a finite reflecting interval with positive smooth \(D_\parallel,w\) the principal decay rate is the minimum of
\[
 \frac{\int w[D_\parallel(f')^2+h f^2]\,ds}{\int w f^2\,ds}.
\]
This follows by integration by parts and expansion in the self-adjoint eigenbasis. A local flux per accessible volume supplies \(h\) if transverse mixing is fast at fixed action. Scaling \(D_\parallel\) and \(h\) separately, the logarithmic sensitivities of the principal rate are the two numerator fractions at the minimizing eigenfunction. Differentiating the stationary quotient cancels its variation through the minimizer. The following cases follow directly.

* Uniform \(h=h_0\) gives rate \(h_0\) for every \(D_\parallel\), with zero sensitivity to slow drift.
* A perfect gate at distance \(\ell\) instead imposes an absorbing boundary. For uniform \(w,D_\parallel\) the slowest cosine mode gives \(\pi^2D_\parallel/(4\ell^2)\).
* For a partially absorbing end with permeability \(k\), the boundary condition \(D_\parallel f'(\ell)=-kf(\ell)\) gives \(z\tan z=k\ell/D_\parallel\), \(0<z<\pi/2\), and rate \(D_\parallel z^2/\ell^2\). It tends to \(k/\ell\) for small right-hand side and to the perfect-gate rate for large right-hand side.

These identify the crossover precisely within that description. An algebraic first-return tail can arise from a distribution of rates over traps. For instance a density \(c r^{\eta-1}\) near zero with \(\eta>0\) contributes \(c\Gamma(\eta)t^{-\eta}\) by integrating \(e^{-rt}\). The rare slow traps control the tail. A single mean transport coefficient cannot predict its exponent. The deterministic test above remains valid without a local diffusion model.

### Deterministic experiment

Use the map of Firmbach, Bäcker and Ketzmerick with actions viewed modulo one for recurrence, lifted for displacement. It is the drift and kick of a time-periodic two-degree-of-freedom Hamiltonian, equivalently a section with three degrees of freedom in extended phase space.
\[
 q_i'=q_i+p_i\pmod1,\quad
 p'_1=p_1+[1.75\sin(2\pi q'_1)+\xi\sin(2\pi(q'_1+q'_2))]/(2\pi),
\quad p'_2=p_2+\xi\sin(2\pi(q'_1+q'_2))/(2\pi).
\]
The longitudinal variable \(p_2\) is exact at \(\xi=0\) and changes by at most \(\xi/(2\pi)\) per kick. The principal transverse resonances are at frequencies 0 and 1/2. Write \(\|p\|\) for distance to the nearest integer. Set \(X=\{\|p_1\|>.46\}\) and \(Y=\{\|p_2+.25\|<w/2\}\). Sample three million independent pseudorandom starts uniformly in the target per parameter pair, with common random numbers across runs. A width of 1 opens the entire axial direction. The width .20 tests a localized return. For that same localized initial ensemble, counts of \(N_X=0\) give the exact unrestricted-target survival count on the identical trajectories. This avoids attributing a change of starting measure to transport.

Classify each 50-step block by the distance of the mean lifted \(p_1\) to 0 or 1/2 modulo one, with tolerance .10. A long central residence requires at least half of the observation interval in a single consecutive run of central blocks. These are frequency labels, not invariant barriers. Propagate the exact tangent map and report both raw counts and counts above finite-time log stretch per step .03, using a unit initial tangent in \(q_1\). This filter selects demonstrably expanding orbit segments and can omit weakly chaotic segments. It is not an infinite-time chaos test. The full output includes threshold sensitivity.

| \(\xi\) | \(w\) | horizon | raw survivors | expanding survivors | no transverse visit | central run ≥ half | single axial absence ≥ half |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1000 | 97 | 80 | 80 | 80 | 0 |
| .01 | 1 | 1000 | 314 | 238 | 238 | 237 | 0 |
| .02 | 1 | 1000 | 465 | 388 | 388 | 388 | 0 |
| .04 | 1 | 1000 | 604 | 541 | 541 | 541 | 0 |
| .01 | .20 | 1000 | 4374 | 4281 | 237 | 543 | 3942 |
| .01 | .20 | 25000 | 596 | 579 | 0 | 8 | 579 |
| .02 | .20 | 25000 | 1230 | 1199 | 0 | 20 | 1196 |
| .04 | .20 | 25000 | 1171 | 1150 | 0 | 45 | 1144 |

The last three columns refer to the expanding survivors. For full width at 1000 steps, median lifted \(p_2\) spans for .01, .02 and .04 are .018, .050 and .099. The long central trapping persists even with frozen \(p_2\). Many trajectories in the coupled cases wander longitudinally during that trapping. At .04, 267 of 541 have span above .1 with long central residence. Their delayed return nevertheless requires leaving the central neighborhood. The experiment identifies a transverse escape limitation, without assigning it to one particular cantorus.

For localized returns at 25000 steps, every expanding survivor has already visited the transverse band. Of the 579 survivors at .01 only 57 lack **any** axial visit, while 522 have visited both sets separately. Yet the median longest interval outside \(Y\) occupies .9994 of the horizon. The median \(X\)-visit fraction is .0922. The median fraction of central blocks is .370, the median longest consecutive central stretch only .026 of the horizon. Nearly all central blocks (99.56% pooled) occur during axial absences. This tail records slow action return across connected layers, not permanent sticking to one channel. Narrowing the observation region can therefore produce a long tail even after transport between channels has repeatedly succeeded.

As a check at 5000 steps the median \(p_2\) spans for expanding localized survivors are .106, .216 and .432 as coupling doubles twice. This is consistent with a kick-scale displacement proportional to coupling over that window. It does not prove a diffusion law. At 100000 steps only 14 expanding localized survivors remain at .04, so no asymptotic power is inferred. At .01 and 25000 steps, even without the expansion filter, 588 of 596 have an uninterrupted axial absence at least half as long as the horizon. The strongest contrast survives this change.

### A direct geometric flux check

For the transverse target $X$ above, compute the one-step volume entering $X$ from its complement per unit initial $p_2$. Under Liouville measure at fixed $p_2$ the drifted angles remain independent uniform even conditional on $p_1$. The torus shear $(q_1',q_2')\mapsto(u,v)=(q_1',q_1'+q_2')$ preserves that measure. The kick magnitude is below the width of the complement. The overlap of an interval of length .08 with a translated complement therefore gives
$$
 \Phi_X(p_2)=\int_{[0,1]^2}\min\left(.08,\left|\frac{1.75\sin(2\pi u)+\xi\sin(2\pi v)}{2\pi}\right|\right)\,du\,dv .
$$
This is exactly independent of axial position. At coupling .01 the $1024^2$ midpoint rule gives .0726342 per unit axial action, with absolute error bounded by .000860. Indeed the integrand changes by at most $(1.75+|\xi|)/(2N)$ within a square about its midpoint on an $N^2$ grid. The verifier checks the zero-coupling integral by splitting at $\arcsin(.08\cdot2\pi/1.75)$.

The population conditioned on surviving many steps is generally far from uniform on these slices. The geometric target flux therefore cannot be substituted for the local escape hazard of the sticky component. In particular no particular intrinsic partial barrier has been identified and the neighborhood escape experiment remains open.

### Interpretation

The longitudinal mechanism here is drift of an approximate action along a connected resonance network in the operational sense of the question. No theorem about exponentially slow transport on an isolated near-integrable Arnold web follows. The long localized gap can include several transverse resonances and time away from regular tori. For an intrinsic near-torus lifetime one should end the clock at escape from the neighborhood and test whether *that escape* is localized along the channel. For a subsequent return to a small observation set one must add the remaining search time. The two measurements above show why a recurrence tail, or a movie showing gradual action drift, cannot alone distinguish these cases.

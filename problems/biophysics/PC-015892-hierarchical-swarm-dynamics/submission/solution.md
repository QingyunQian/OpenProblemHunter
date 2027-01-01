# PC-15892 · One interacting Langevin swarm with laboratory layering and a scale-free field regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[One interacting-agent model for both quiescent laboratory midge swarms and critical natural swarms](https://openrsi.foundation/openrsi-physics/commons/p/PC-015892/)

**Full solution**

The same coupled position, velocity and acceleration equations give a short correlation length, low polarization, layered vertical positions, the measured order and decrease of the spring constants, Gaussian velocities and exponential acceleration tails in one regime. Extending the interaction hierarchy produces a connected first zero at 0.4963 of the side, susceptibility of order $L^{18/7}$ and relaxation time of order $L^{1.2}$ for linear size $L$.

A constructive answer to the stated modeling task. The social hierarchy and hover-center distribution are model inputs. The scaling powers are calibrated, not universal predictions. Results concern ensemble statistics and finite-size scaling, without a fit to individual trajectories or a claim that these are the actual biological interactions.

## Construction

I address the list of observables in the question. I use social groups with fixed membership during a recording, not a metric neighbor rule. Group membership can be randomly relabelled. The model has genuine forces between insects. Neither an external signal shared by the swarm nor a prescribed motion of its center is needed.

Assign hover centers $a_i$ and let physical positions be $x_i=a_i+y_i$. Work in each Cartesian component with the same grouping, independently conditional on the geometry and rates. Use nested groups of $8^j$ insects, $0\le j\le J$. Let $P_j$ average within each group, $P_0=I$, and take orthogonal projections $Q_j=P_j-P_{j+1}$ for $j<J$, $Q_J=P_J$. Use
$$S=I+c\sum_{j=1}^J 2^{j\alpha}P_j,\quad
s_j=1+c\sum_{l=1}^j2^{l\alpha},\quad
\tau_j=t_0\,2^{jz}/\lambda .$$
Here $s_j$ is the eigenvalue of $S$ on $Q_j$. A rate $\lambda>0$ can be attached to each top group. In an orthonormal basis for each group and each $Q_j$ run
$$
 dy=v\,dt,\qquad dv=(-y/\tau_j^2+h/\tau_j)\,dt,\qquad
 dh=-(h+v)\,dt/\tau_j+\sqrt{2s_j/\tau_j}\,dW,
$$
with independent scalar Brownian motions. Transform back orthogonally. In real coordinates the first force is $-\sum_j\tau_j^{-2}Q_j y$. For just one level it is $-y_i/\tau_0^2+(\tau_0^{-2}-\tau_1^{-2})\overline y_{\rm group}$. Moving a peer changes the acceleration even at fixed noise. The auxiliary propulsion variable relaxes to the negative velocity, giving smooth velocities with fluctuating accelerations.

In variables $(y/\tau_j,v,h)$ and time $t/\tau_j$ the drift matrix has rows $(0,1,0),(-1,0,1),(0,-1,-1)$. Its symmetric part dissipates only $h$, but an eigenmode avoiding $h$ must have $v=y=0$, so it is stable. The stationary covariance is $s_j I$ by direct substitution. Thus velocities have covariance $S$, independent of all same-time positions. The velocity autocovariance in each mode is $s_j f(t/\tau_j)$ with $f$ the middle diagonal entry of the matrix exponential. It starts at one and decays exponentially in envelope.

## Short interaction range

Take $J=1$, $\alpha=18/7$, $z=6/5$, $t_0=0.68$ and $c=8g/((1-g)2^\alpha)$ with $g=0.38$. Units are body lengths and a common time unit. The velocities have variance $V=1/(1-g)$, correlation $g$ within an octet and zero across octets. Let $\lambda^2=1/2+E$ with independent unit mean exponential $E$ per octet. Pool stationary samples over these quenched rate draws. Each acceleration component conditional on $\lambda$ has variance
$$\frac{2\lambda^2}{8t_0^2}(7+s_1 2^{-2z}).$$
Consequently its marginal is a Gaussian convolved with a Laplace law: averaging a Gaussian characteristic function over $E$ multiplies a Gaussian by $(1+\mathrm{const}\cdot k^2)^{-1}$. The velocity component stays exactly Gaussian. Exponential tails here refer to the pooled law. A finite recording at fixed rates sees a finite mixture.

Use one shared center per octet drawn independently around a fixed marker. Let $R=5(N/64)^{1/3}$. The two horizontal center coordinates are independent centered Gaussians of width $R$. The vertical center distribution is an equal mixture with means $R(-1.55,0,1.55)$ and widths $R(0.22,0.27,0.33)$. This models three preferred hover strata and a narrower bottom stratum. The observed distribution convolves each with a centered Gaussian of variance
$$U t_0^2/\lambda^2,\qquad U=(7+s_1 2^{2z})/8,$$
and mixes over rates. Hence layering is vertical only. The center statistics are specified before adding the interacting fluctuations.

Use the restoring slope from least-squares regression of acceleration against position relative to the marker. Stationarity of $\mathbb E[xv]$ gives $k_i=V/\mathbb E x_i^2$. With $w=U t_0^2\mathbb E(1/\lambda^2)$ the denominators are $R^2+w$ horizontally and $[(2\cdot1.55^2+0.22^2+0.27^2+0.33^2)/3]R^2+w$ vertically. Thus both decrease in strength with rms radius and the vertical one is weaker. A globally linear conditional mean acceleration is not needed for this regression.

For the first zero use velocity fluctuations about the instantaneous sample mean. After centering, off-diagonal covariances divided by $V$ are $g-b$ in the same octet and $-b$ otherwise, $b=(1+7g)/N$. Write $p_s,p_d$ for densities of pair distances in those two cases. Then the zero is given by
$$7(g-b)p_s(r)=(N-8)b\,p_d(r).$$
For $p_s$ the relative displacement variance per coordinate is $2t_0^2/\lambda^2$ because the common mode cancels. For $p_d$ add the two single-site displacement variances to the two center variances conditionally on the strata and use the difference in centers' means. Angular averaging and mixing gives the integrals in [swarm.py](../swarm.py). At the reported sizes each cross-group conditional variance exceeds the largest within-group one. Dividing out $r^2$ and multiplying both sides by $\exp(r^2/(8t_0^2))$ therefore makes the left side decreasing and the right increasing (pair opposite directions to get a hyperbolic cosine). The bracketed zero is the first.

| N | First zero | rms radius | horizontal slope | vertical slope | mean polarization |
|---:|---:|---:|---:|---:|---:|
|56|3.487|9.50|0.0648|0.0399|0.224|
|72|3.570|10.28|0.0555|0.0340|0.198|
|96|3.664|11.25|0.0464|0.0283|0.172|

Polarization is the length of the mean of unit velocity directions. The estimates use 5,000 independent stationary draws per size, with standard errors below 0.0014. At all three sizes the calculated vertical density at every nominal stratum center exceeds both intervening midpoint densities, giving separated maxima. The short length is approximately constant over this size range. I do not claim exact constancy as $N$ tends to infinity for Gaussian displacements.

## Extended interaction range

Use the same equations and exponents, now with $\lambda=1$ and centers on a cubic grid of side $L=2^m$, unit spacing, $N=L^3$. A random global orientation is optional. Use the nested dyadic cubes and $J=m$. Thus the hierarchy now reaches the system size. The full mean mode cancels on centering the velocities. The uncensored velocity variance per insect tends to a finite positive constant since $\alpha<3$. The mean velocity has variance of order $L^{\alpha-3}$. Even the mean of unit directions tends to zero in mean square: for a Gaussian pair the correlation of centered square-integrable scalar functions is bounded by their maximal coordinate correlation, by orthogonal Hermite expansion. Sum this bound over pairs and use the row sum of $S$. The coefficient $c$ may be reduced in the field regime to reduce finite-size polarization without changing powers.

Here is a calculation of the first zero from **physical positions**. Form the signed shell measure for separation $|x_i-x_k|/L$, weighting ordered pairs by expected centered velocity product per insect, in one component. More precisely average the product times the bin indicator together, dividing the sum by $N$. Dividing further by the pair count or a constant component variance does not change signs. Use macroscopic bins, taking the size limit first and then shrinking bins. If $s$ is scaled distance, define
$$B(s)=\mathbb E_{\bf n}\prod_{i=1}^3(1-s|n_i|)_+$$
for uniform unit direction. The distance density in a unit cube is $4\pi s^2 B(s)$ by the volume of overlap of translated cubes. The limiting shell measure after dividing by $L^\alpha$ has density
$$4\pi c s^2 \sum_{a=1/2,1/4,\ldots} a^\alpha\{a^{-3}B(s/a)-B(s)\}.$$
Indeed after mean subtraction $P_j$ becomes $P_j-P_m$, giving a uniform within-cube pair minus a uniform whole-swarm pair, at $a=2^j/L$. Each fixed relative scale gives the cube limit, and the omitted small scales have total variation bounded by a geometric tail. The identity contribution and the diagonal are negligible in this normalization. Also the displacement variance is $O(\sum_{j\le m}2^{j(\alpha+2z-3)})=O(L^{69/35})$. Thus displacements divided by $L$ vanish in probability. Independence from same-time velocities justifies using the actual positions in each bin. The small margin in this exponent allows slow finite-size convergence.

For $0\le s\le1$, integrating the absolute coordinate products on the sphere gives $B(s)=1-3s/2+2s^2/\pi-s^3/(4\pi)$. The largest positive term alone balances all negative terms at the root of
$$B(2s)-B(s)/[8(1-2^{-\alpha})]=0.$$
On $[0,1/2]$ the polynomial on the left is decreasing (its derivative increases and is negative at $1/2$). It changes sign between 0.45 and 0.5. Smaller positive terms vanish there because $\sqrt3/4<0.45$. Thus this is exactly the first crossing, at $s_*\simeq0.49630$. The maximum cumulative correlation up to that first zero, divided by the component variance, scales as $L^\alpha$ with a strictly positive coefficient. This is the connected susceptibility convention used here.

For a lag $t$ use the same bins at the initial time and the second velocity at $t$. Conditional on initial positions, the covariance kernel is obtained by replacing the mode weight $s_j$ on $Q_j$ by $s_j f(t/\tau_j)$. The other initial coordinates and future innovations have zero covariance with the first velocity. For $t=u t_0 L^z$, every fixed relative scale now has a limiting weight after normalization, proportional to $a^\alpha f(u/a^z)$. The projection $Q_j$ gives the difference of pair measures in cubes of sides $a$ and $2a$ on the scaled coordinates. The absolute sums again have a geometric majorant. Hence the cumulative correlation at the static first zero has a continuous scaling function of $u$, positive at zero and tending to zero at infinity. Convergence is uniform for bounded $u$ by truncation. The first half-decay time is consequently of order $L^{6/5}$. This is an initial-distance lag statistic. The value 1.2 targets the earlier dynamic collapse, without claiming to match every later fit or every time estimator.

One can parameterize the approach to the field regime by an inverse interaction range. For example, retain scales with $2^j\le u_c^{-7/20}$ up to the system size, with $u_c$ a dimensionless screening control. Along the finite-size crossover $u_c=L^{-20/7}$ the first zero and susceptibility then scale as $u_c^{-0.35}$ and $u_c^{-0.9}$ respectively. These last exponents depend on the screening law by construction. They do not identify the biological control parameter. The simultaneous constraints on motion are substantive: the stationary velocity variance must stay finite and the displacement variance must be subquadratic, requiring $\alpha<3$ and $\alpha+2z<5$ in this version.

The model is an existence example with a falsifiable limitation. In the laboratory setting it predicts stronger correlations within long-lived social groups at fixed pair distance and a broader acceleration distribution across groups than within one group. Exchange of neighbors, emergence of layers from homogeneous initial data and a universal microscopic origin for the screening law are outside the construction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015892/)

- [Whodunnit? The case of midge swarms](https://arxiv.org/pdf/2602.10242) and [the related Commons description of field exponents](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/794.json) (PC-015890).
- [Laboratory stratification](https://pmc.ncbi.nlm.nih.gov/articles/PMC8298516/) and [Langevin modeling](https://pmc.ncbi.nlm.nih.gov/articles/PMC5805982/).
- [Dynamic scaling in natural swarms](https://sedici.unlp.edu.ar/bitstream/handle/10915/124265/Dynamic_scaling_in_natural_swarms.pdf-PDFA.pdf?isAllowed=y&sequence=1), Fig. 2, and [Natural swarms in 3.99 dimensions](https://arxiv.org/abs/2107.04432) for a different exponent estimate.

## Prior work on this problem

The problem contrasts laboratory Langevin models and confined alignment models. Prior work also models acoustic forces, critical swarms and stratification. Here an explicit hierarchical force law gives a stationary measure, a measured-position correlation calculation and a dynamical scaling limit in one model. I found no previous Commons submission for this ID.

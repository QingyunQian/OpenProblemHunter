# When a relaxed velocity autocorrelation still gives the wrong current law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Model and answer

Equal hard rods of length $a>0$ have ordered centers $x_i(0)=(i-\tfrac12)(a+1/r)$, $i\in\mathbb Z$. Write $b=1+ar$, so the number density is $\rho=r/b$. Hold the positions fixed. Give each center an independent stationary velocity $V=S C$. The sign $S=\pm1$ flips at rate $g$, and the speed $C$ switches between two distinct positive values $c_1,c_2$ at rate $g\delta$ in either direction, independently of the sign. Take $0<\delta\le1$ and allow it to tend to zero with $g$. Elastic collisions exchange velocities. This is a weak stochastic breaking of the equal-mass integrable gas. Any positive pair of rates mixes all four velocity populations. Number survives. Units of speed may be chosen so $c_1=1$.

Let $J$ denote the signed number transferred from left to right through zero by time $t$, using the right half-line $(0,\infty)$. For a symmetric random displacement $X$ set
$$
p_X(u)=\Pr(X>u),\qquad
\mathcal L_k(X)=\int_0^\infty
\log[1+2(\cosh k-1)p_X(u)(1-p_X(u))]\,du .
$$
The following bound holds **at every time**, including the concentration fronts of the ballistic particles:
$$
\left|\log\mathbb E e^{\lambda J}
-r\mathcal L_{\lambda/b}\left(\int_0^t V_s\,ds\right)\right|\le 4|\lambda| .
\tag{1}
$$
Here the displacement uses a single freely moving velocity chain. This gives the entire leading log generating function for real $\lambda$ without sampling a many-body system. The estimate is uniform in the rate ratio. For example the characteristic function for $gX$ is
$\pi^T\exp\{gt[Q_\delta+i\xi\operatorname{diag}(V)]\}{\bf1}$,
where $Q_\delta$ has sign and speed rates $1,\delta$, and $\pi$ is uniform. Thus (1) is also a finite-matrix crossover formula.

### Proof of (1)

Remove length $a(i-\tfrac12)$ from rank $i$. On this free line sort the independently evolved points $z_i+X_i$, $z_i=(i-\tfrac12)/r$, then put back the removed lengths. The independent Markov clocks can be reassigned at collisions by memorylessness. This gives exactly the rod dynamics. Ties can be sorted by either convention as only values of the order statistics matter. With bounded velocities at fixed time the indexing is defined by counting from the unperturbed ranks at infinity, equivalently by taking a sufficiently large finite file for each local observation.

Introduce
$$
H(y)=\sum_i\left[{\bf1}_{z_i+X_i>y}-{\bf1}_{i\ge1}\right].
$$
There are finitely many nonzero summands. Rank $1-n$ is on the positive physical side exactly when $H(a(n-\tfrac12))\ge n$. This is the event $J\ge n$. In law $H(j/r)=H(0)-j$ for each integer $j$ by relabeling. Monotonicity in $y$ gives
$$
\Pr(H(0)\ge n+\lceil ar(n-\tfrac12)\rceil)
\le \Pr(J\ge n)\le
\Pr(H(0)\ge n+\lfloor ar(n-\tfrac12)\rfloor).
$$
Thus under a common quantile coupling $J$ lies between $\lfloor(H(0)+ar/2)/b\rfloor$ and $\lceil(H(0)+ar/2+1)/b\rceil-1$. In particular $|J-H(0)/b|\le2$. This costs at most $2|\lambda|$ in log MGF.

For $H(0)$ the Bernoulli variables on the left and right are independent. Their log factors are $\log[1+(e^{\pm k}-1)p_X(u)]$ for positive distance $u$ on the free line, allowing a weak inequality for the reflected sign. Each is monotone with total variation at most $|k|$. Replacing each midpoint sum by $r$ times the integral therefore loses at most $|k|$, including the effect of ties. The choice of inequality at atoms disappears under integration. Multiplying the two factors inside the logarithm proves (1). The proof up to here works with arbitrary bounded symmetric independent identically distributed displacements.

## Three scales and two distinct diffusive limits

$\mathcal L_k$ is positively homogeneous in the displacement. It is continuous in the first Wasserstein distance, uniformly on compact field sets, by the bounded derivative of the logarithm with respect to $p$ and the integrated CDF formula for that distance. Thus weak convergence with uniformly integrable first moments suffices.

1. **Ballistic and kinetic.** Put $s=gt$ and let $Y_s$ be the integrated unit-rate chain. At diverging $t$ with $s\to0$, the log MGF divided by $rt$ tends to $\mathcal L_{\lambda/b}(V_0)$. For $c_1=1,c_2=3$ this is $\log(1+H/4)+2\log(1+3H/16)$ with $H=2(\cosh(\lambda/b)-1)$. For any $s>0$ the leading expression is $(r/g)\mathcal L_{\lambda/b}(Y_s)$. This resolves the first collision-time crossover.

2. **Fast sign relaxation with a finite number of speed changes.** Take $s\to\infty$, $s\delta\to h<\infty$. In units $\ell=\sqrt{t/g}$,
$$
X/\ell\ \Rightarrow\ \sqrt{A_h}\,Z,\qquad
A_h=\int_0^1 C_h(u)^2du ,
$$
where $C_h$ is a stationary rate-$h$ two-state speed chain on the unit interval and $Z$ an independent standard normal. The log MGF divided by $r\ell$ tends to $\mathcal L_{\lambda/b}(\sqrt{A_h}Z)$. In particular $h=0$ retains a two-Gaussian mixture and all finite $h$ have two no-switch atoms in the mixing law.

To see the limit, couple the speed chains using a unit Poisson process whose time argument is $s\delta u$. The finitely many change points converge almost surely. The integrated unit-rate sign divided by $\sqrt s$ converges as a process to standard Brownian motion. Indeed its corrector is $S/2$, its martingale has bracket per time one and bounded jumps, and the endpoint term vanishes after normalization. Independence and summation over the speed intervals give the stated mixture. The velocity covariance in unit time is bounded by $\max c_i^2 e^{-2|u|}$, giving the uniform second-moment bound needed for $\mathcal L$.

3. **One-density diffusion.** When $s\delta\to\infty$, define $\mu=(c_1+c_2)/2$, $w=(c_1-c_2)^2/4$ and $V_\delta=\mu^2+w/(1+\delta)$. Then
$$
\frac{\log\mathbb E e^{\lambda J}}{r\ell}
=\mathcal L_{\lambda/b}(\sqrt{V_\delta} Z)+o(1).
\tag{2}
$$
This follows even for triangular arrays. The unit-rate Poisson corrector is
$\phi=S[\mu/2+(C-\mu)/(2+2\delta)]$, since $-Q_\delta\phi=V$. The martingale bracket density is bounded uniformly and has invariant mean $2\langle V,\phi\rangle=V_\delta$. Its time-average variance is $O(1/(s\delta))$ by spectral decay of the reversible four-state chain. The bounded jumps after division by $\sqrt s$ satisfy Lindeberg. The martingale central limit theorem, removal of the bounded corrector and the moment bound prove (2), taking subsequences of $\delta$ if needed.

### Why the second condition is necessary

The velocity autocorrelation equals $e^{-2g|t|}(\mu^2+w e^{-2g\delta|t|})$. Its integral is $D_0=V_\delta/(2g)$. There is **no slow tail on the scale $1/(g\delta)$** in this two-point observable.

In contrast, $\partial_k^2\mathcal L_k(X)|_{0}=\mathbb E|X-X'|/2$ for independent copies, by integrating the probability of separation by a cut. In the mixture limit this is
$$
\frac{\mathbb E\sqrt{A_h+A'_h}}{\sqrt{2\pi}}
<\frac{\sqrt{2(\mu^2+w)}}{\sqrt{2\pi}}
$$
for every finite $h$, by strict concavity and the distinct no-switch values. These are also the limiting variances after restoring the factor $r\ell/b^2$: the free Bernoulli variance sum has bounded quadrature error and the bounded quantile coupling changes a variance of order $\ell$ by at most $O(\sqrt{\ell}+1)$. Thus (2) fails even near zero field along any bounded-$s\delta$ subsequence of the sign-relaxed regime. The two speeds must be distinct for this obstruction. A single-speed gas has no second clock.

In space, the free kinetic scale is of order $c/g$ and the second scale of order $c/(g\sqrt\delta)$ for comparable fixed speeds $c$. Physical density wavelengths are stretched by $b$ around the homogeneous state. For a diffusive observation at physical length $L$ the criterion is $g\delta L^2/(b^2D_0)\gg1$, up to a fixed width convention. For example $\delta=g^\alpha$ in dimensionless units gives time scales $g^{-1}$ and $g^{-1-\alpha}$.

## Matching the quenched macroscopic fluctuation theory

On the free line the path cost of independent diffusers from a flat fixed initial density is
$$
\int dt\,dz\,\frac{(\tilde j+D_0\partial_z c)^2}{4D_0 c},\qquad
\partial_t c+\partial_z\tilde j=0 .
$$
For the hard rods let $dn=\rho\,dx-j\,dt$ be the rank differential and $z=x-an$, anchored at the initial origin. Conservation gives $c=\rho/(1-a\rho)$, $\tilde j=j/(1-a\rho)$, $\partial_z c=\partial_x\rho/(1-a\rho)^3$. The Jacobian gives the physical density cost
$$
\int dt\,dx\,\frac{[j+D_0(1-a\rho)^{-2}\partial_x\rho]^2}{4D_0\rho}
$$
with fixed initial density and no initial entropy term.

For completeness the contraction to a **physical** cut matters. For independent Brownian paths the log generating functional of the net count from the initial origin to a final free cut $y$ is, at continuum density $r$,
$$
K(k,y)=r\mathcal L_k(\sqrt{2D_0t}Z)-rky .
$$
Translate the starting-coordinate integral by $y$. The final indicator is unchanged and only the initial half-line subtraction changes. This is also the optimum for the displayed free action. For a final multiplier $\exp(k{\bf1}_{z>y})$ solve the backward heat equation for $F$ with that final value. Completing the square for the drift gives the upper value $\int r\log F(z,0)\,dz$ before subtracting the initial indicator, attained by drift $2D_0\partial_z\log F$. Equivalently this is the entropy variational principle on each independent path. Use a finite starting interval followed by its infinite-volume limit, or smooth the step and take the limit. The subtracted integrals converge by Gaussian tails. The tilt ranges over all currents since the Gaussian transition has positive probability on both sides at every starting point and the tilted active interval grows without bound.

For a prescribed physical transfer $Q$ the terminal free cut is $aQ$ and the count there is $Q$. Under the positive-density coordinate map this is equivalent to the physical constraint. Hence its cost is $\sup_k\{k b Q-r\mathcal L_k(\sqrt{2D_0t}Z)\}$. Dualizing gives exactly (2) at leading order. The intermediate mixture has the same limiting single-particle diffusivity as $\delta\downarrow0$ but cannot be described by this scalar MFT.

## Relation to earlier work

[Submission 7436](https://github.com/OpenRSI-Foundation/physics-commons/issues/7436) uses annealed positions and fixed generator shape. Quenched positions change the contraction, even at a fixed rate ratio. Here the lattice shift yields a bounded all-time generating-function error, and closing the relative speed gap yields an entire family of intervening current laws. [Initial-condition effects](https://arxiv.org/abs/2306.13613), [reversal dynamics](https://arxiv.org/abs/2604.21553), [single-file large deviations](https://arxiv.org/abs/1405.1014), [Brownian rod MFT](https://arxiv.org/abs/2607.14073) and [equilibrium hard-rod currents](https://arxiv.org/abs/2610.03180) are prior context. The result concerns the specified stochastic perturbation, with the ordered positions fixed and the velocity marks averaged. It does not require a universal relaxation-time ansatz.

# PC-3275 · Preparing a persistent annular circulation with an incoherent gain grating

**Answer for the circulation diagnostic.** Yes in a single-radial-band, locally saturating dye model. A rotating intensity grating selects two adjacent angular modes with unequal amplitudes. After the grating is removed, a spatially uniform incoherent pump sustains a stable circulating state even with a weak static obstacle. The resulting current can have either sign for the **same final apparatus**. The mechanism is local gain depletion and energy filtering, with zero conservative photon nonlinearity. This is a nonequilibrium winding response. It does not imply an equilibrium helicity modulus, a sound cone or a positive Landau critical velocity.

## 1. Apparatus and model

Use an annular transverse trap of radius $R$, freeze the radial mode and retain angular harmonics $|m|\le M$, $M\ge2$, in the gain band. Let $\mathcal P$ denote that orthogonal projection. Higher radial and angular modes are assumed detuned or strongly damped. With angular coordinate $\theta$ and time measured in units of the inverse quadratic filtering rate, consider

$$
\partial_t\psi=(1+iK)\partial_\theta^2\psi+
\mathcal P[(g(\theta,t)-|\psi|^2-iV(\theta))\psi].
\tag{1}
$$

The conservative dispersion rate before rescaling is $\hbar/(2m_{\rm ph}R^2)$. Its ratio to the filtering rate is $K>0$. The real Laplacian is the leading loss of net gain with mode energy from dye absorption and emission. The field equation has no $-i|\psi|^2\psi$ term. No optical phase is supplied by the pump. The local real saturation does matter.

For example, let $F$ be a local excited dye fraction with pump rate $P$, other decay $\gamma$, emission and absorption coefficients $e,a$ and mirror loss $\kappa$. At the band center the photon **number** gain is $eF-a(1-F)-\kappa$, and the molecular equation has a stimulated term $-[eF-a(1-F)]|\psi_{\rm phys}|^2$ with the appropriate density conversion. In terms of the amplitude gain $h=[(e+a)F-a-\kappa]/2$, the pump and decay contribution to $\dot h$ is $(P+\gamma)(h_0-h)$ with $h_0=[(e+a)P/(P+\gamma)-a-\kappa]/2$. The stimulated term is proportional to $-(\kappa+2h)|\psi_{\rm phys}|^2$. Expand about threshold with net rates small compared with the gross loss and dye rates. Scale intensity to set the saturation coefficient to one. In filtering units one obtains the local rate model

$$
\tau\partial_t h=g-h-(1+\eta h)|\psi|^2,\qquad
\partial_t\psi=(1+iK)\partial_\theta^2\psi+\mathcal P[(h-iV)\psi].
\tag{2}
$$

Here $\eta$ is small for large gross mirror loss in filtering units, and $\tau$ is the reservoir response time. Weak fractional modulation about a large positive threshold pump makes the fractional variation of $P+\gamma$ small. Negative $g$ means below threshold. It requires no negative optical intensity. Equation (1) is the fast-reservoir, small-$\eta$ limit. We take the gain slope smooth over the retained band and neglect molecular diffusion over the relevant fringes. This is a specified regime, with continued incoherent replenishment. The [orbiting-pump calculation](https://arxiv.org/abs/2104.11002), [vortex calculations](https://arxiv.org/abs/2006.11095) and [reservoir analysis](https://arxiv.org/abs/2611.41511) motivate the distinction between conservative interactions, thermalization and gain saturation.

## 2. Uniform maintenance after stirring

Set $g=4$ and first $V=0$. The two exact solutions
$$
\psi_q=\sqrt3\,e^{iq\theta-iKt+i\phi_0},\qquad q=\pm1
$$
have constant density. In the comoving phase frame, linearization for sideband $l$ coupled to the conjugate sideband $-l$ gives diagonal entries
$-3-(1+iK)(l^2+2ql)$ and
$-3-(1-iK)(l^2-2ql)$ with off-diagonal entries $-3$. The largest eigenvalue of the Hermitian part is

$$
-3-l^2+\sqrt{9+4l^2}\le -(4-\sqrt{13})<0,\qquad |l|\ge1.
$$

A missing sideband at a band edge gives a principal submatrix and satisfies the same bound. At zero offset the amplitude eigenvalue is $-6$ and the common phase is neutral. Thus each solution attracts an open set modulo common phase. The attraction neighborhood can be taken uniform in $K$ for fixed $M$. In the Euclidean mode norm choose the nearest phase on the solution circle. The residual is orthogonal to its phase tangent. Its squared-distance derivative gets no contribution from the derivative of that phase. The linear Hermitian estimate applies and the cubic remainder contributes at most $C_M(\|u\|^3+\|u\|^4)$ to the derivative for residual $u$. The dispersion is skew and gives no $K$-dependent growth in this bound.

A small static real potential changes the rotating wave smoothly. Fix a phase by requiring its $q$ coefficient to be positive real, and solve the steady equations with unknown common frequency. The phase is the only zero direction and the frequency column supplies its missing direction. The implicit function theorem and transverse stability give a nearby attracting relative equilibrium for each sign. Since $\|\delta\psi\|_\infty\le\sqrt{2M+1}\|\delta\psi\|_{\rm modes}$, the wave stays nonzero for sufficiently small perturbations and its integer winding cannot change. A weak obstacle may therefore remain in place indefinitely in the deterministic model. This includes a potential proportional to $\cos 2\theta$, which directly couples the opposite circulation harmonics.

Measure the coherent field, e.g. by phase-referenced tomography around the annulus, and the angular-mode populations. The conservative particle flux is proportional to $\operatorname{Im}\psi^*\partial_\theta\psi$. The associated phase circulation and mean angular momentum are

$$
\oint {\bf v}\cdot d{\bf l}=\frac{2\pi\hbar}{m_{\rm ph}}\,{\rm wind}(\psi),\qquad
\frac{\langle L_z\rangle}{\hbar}=\frac{\sum_m m|a_m|^2}{\sum_m |a_m|^2}.
$$

The latter is close to $q$ and equals it on the pure wave. It need not be exactly integer in the deformed state. Density evolution also includes filtering and local source terms. Quantized phase circulation and a nonzero direction-sensitive current after withdrawal of the grating are the test, rather than motion of an intensity maximum.

## 3. Reaching the basin without a coherent seed

For positive circulation apply the real gain profile

$$
g=-1/2+8\cos(\theta-3Kt),\qquad V=0
$$

for a preparation interval, then switch to $g=4$ with **no modulation**. Mirror the profile for the other direction. A small random spontaneous seed is sufficient. The exactly empty deterministic solution cannot grow without a seed.

Here is an existence argument for finite $M$ and sufficiently large finite $K$. In interaction coordinates $a_m=e^{-iKm^2t}b_m$, the resonant upward transition has $(m+1)^2-m^2=3$, hence only $1\to2$, and the conjugate is its reverse. In the cubic convolution the relations $i-j+l=m$ and $i^2-j^2+l^2=m^2$ force $i=j$ or $l=j$. The averaged saturation is therefore $-(2P_b-|b_m|^2)b_m$ with $P_b=\sum |b_m|^2$. All discarded harmonics have frequencies that are nonzero integer multiples of $K$. For a fixed finite time interval their effect is $O(1/K)$: integrate each oscillatory term by parts using the bounded amplitudes and bounded first derivatives in the interaction frame, then apply Gronwall. A bound follows from the total-power equation, since the dispersion drops out and the pump is bounded. This works separately on the two intervals with any initial grating phase.

The averaged linear growth matrix on $(1,2)$ during stirring is
$$
\begin{pmatrix}-1.5&4\\4&-4.5\end{pmatrix}.
$$
Its leading exponent is $-3+\sqrt{18.25}>0$, and every other exponent is negative. The growing eigenvector has $|b_2/b_1|=(\sqrt{18.25}-1.5)/4<1$. For a seed of size $\xi$ with nonzero projection on this eigenvector, end the stir when its *linear* growing amplitude reaches a fixed small $\delta$. The actual averaged state differs from that growing component by $O(\delta^3)+o_{\xi\to0}(1)$. Indeed variation of constants bounds the cubic term by a constant times the integral of $e^{\lambda(t-s)}(\xi e^{\lambda s})^3$ with leading exponent $\lambda>0$, closing a bootstrap for small $\delta$ and a fixed nonzero relative projection. Components outside the resonant pair have only diagonal damping and vanish with the seed. A fixed duration works on an open range of seeds with comparable projection. There is no requirement of a fixed seed phase.

After the switch the two-mode averaged subspace is invariant. For $x=|b_1|^2>y=|b_2|^2>0$,
$$
\dot x=2(3-x-2y)x,\qquad
\dot y=2(-y-2x)y,\qquad
\frac{d}{dt}\log(y/x)=2(-3+y-x).
$$
The ratio goes to zero exponentially and $x\to3$. The post-switch target is also stable against all other averaged components, whose limiting amplitude growth rates are $4-m^2-6<0$. Choose first a finite time bringing the resonant solution well inside the uniform attraction neighborhood of Section 2. Then take the unwanted seed components sufficiently small and $K$ sufficiently large for both fixed intervals. Continuous dependence and the averaging estimate put the true solution in that neighborhood. The stability argument, rather than infinite-time averaging, now gives persistence. The static test obstacle may be introduced after settling. The mirrored construction selects $q=-1$.


## 4. Reservoir, noise and controls

One finite-band version of (2) retains real gain harmonics through $2M$, projecting the reservoir equation onto them. At zero $\eta$ this contains the entire intensity. For small $\eta$ the fast linear relaxation matrix at fixed field is $I+\eta\mathcal P_{2M}|\psi|^2\mathcal P_{2M}$, positive with lower bound one. For fixed $K,M$ its equilibrium is smooth and differs from $g-|\psi|^2$ by $O(\eta)$ on bounded sets. Variation of constants gives a decaying initial layer and $O(\tau)$ tracking error on each smooth interval, with a constant depending on the grating frequency. For example require $\tau K\ll1$ and negligible smearing of the grating. The layer only contributes $O(\tau)$ to the field over a fixed interval. At the maintained wave, linearization has fast stable eigenvalues of order $-1/\tau$ and the remaining eigenvalues approach those of the eliminated equations by the Schur complement. The uniform-pump solution has $h=1$ and intensity $3/(1+\eta)$ for $q=\pm1$. Thus small positive $\tau,\eta$ preserve preparation and orbital stability, and the weak-obstacle continuation still applies. The limits here choose $K$ first. They do not assume arbitrarily fast dye response at every physical pump frequency.

For a finite stochastic device, persistence is metastability. For instance add finite-band complex spontaneous noise with amplitude $\sigma$ and bounded covariance. Inside a narrow tube of radius $r$ about the stable circle the noiseless flow contracts distance by a fixed factor in some time $t_b$. Start in the half-radius tube and choose the time for a factor at most $1/2$. On this bounded tube a finite Lipschitz constant $L$ suffices. An additive noise increment with path supremum below $r e^{-Lt_b}/4$ keeps the process in the tube and returns it to the half-radius tube by Gronwall. Gaussian maximal bounds and a union bound give escape probability at most $C n_b e^{-c/\sigma^2}$ in $n_b$ such intervals for fixed model parameters, with positive constants depending on the tube. A thinner tube than the first possible field zero also protects winding. Phase diffusion around the circle is harmless to winding. This is a weak-noise statement, not a lifetime calibration.

The stationary pump has no rotational preference. A no-stir run distinguishes spontaneous startup from the selected sign. An additional physical control replaces local depletion by a well-mixed single gain depending only on total power. With $V=0$ after switching, the nonzero-mode to zero-mode amplitude ratio is then proportional to $e^{-m^2t}$ whenever the zero mode is seeded. In particular a transient vortex-like interference pattern in this control cannot certify persistent circulation. This distinction isolates dissipative spatial feedback. If even gain saturation is forbidden, (1) is no longer the model. A purely linear uniform pump with quadratic filtering does not stabilize the two circulating attractors.

## 5. Reproducible finite example

[The calculation](verify.py) uses exact Fourier convolutions, an incoherent random complex initial seed of scale .002 per real component, $K=20$, grating applied from $t=-9$ to zero, uniform maintenance throughout $t>0$ and optional $V=.12\cos(2\theta)$ from $t=4$ through 12. We compute winding by counting roots inside the unit disk after multiplying the Laurent polynomial by $z^M$. A positive sampled dominance margin
$(2|a_q|-\sum|a_m|)/\sqrt{\sum|a_m|^2}$
also certifies winding $q$ by continuous deformation at each sampled time. It is not a continuous-time error bound. In the table $q$ denotes the requested sign and $L$ is in units of $\hbar$.

|setup|winding at 0, 4, 12|$L(0)$|$L(12)$|final fraction in requested mode|
|---|---|---:|---:|---:|
|$M=3$, positive, no obstacle|1, 1, 1|1.30691|1.00000|1.00000|
|$M=3$, negative, obstacle|−1, −1, −1|−1.30691|−.99919|.99960|
|$M=5$, positive, obstacle|1, 1, 1|1.30688|.99919|.99960|
|$M=3$, positive, obstacle, $\tau=.005,\eta=.01$|1, 1, 1|1.30200|.99915|.99957|
|$M=3$, no grating or obstacle|0, 0, 0|0|0|1 in mode 0|
|$M=3$, positive, globally depleted gain, obstacle|1, 0, 0|1.32500|0|0|

[Output](check_output.txt) includes seed variations, finite rotating-frame linear growth, the smallest sampled margins, and tolerance and band checks. In the main positive obstacle comparison the minimum sampled margin stayed above .146 at both cutoffs. The rotating pattern initially includes multiple modes but the post-drive angular momentum settles to essentially one quantum per photon. Both circulation directions persist in the same unmodulated geometry. The example is dimensionless. Testing a given dye requires measuring the filtering, local saturation, reservoir relaxation, diffusion, radial gap and spontaneous noise before interpreting the predicted persistence time.


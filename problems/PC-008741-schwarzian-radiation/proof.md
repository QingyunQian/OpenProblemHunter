# Neutral emission below the Schwarzian scale of a regular black hole

## Answer

[PC-8741](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8741) fixes the spherical sector. It does **not** fix a unique neutral radiative sector. In particular a pure metric theory does not automatically have a radiating scalar monopole. We give the channel-dependent answer, an explicit obstruction to inferring radiative dynamics from $h$, and a normalized result for a minimally coupled massless scalar if such a neutral probe is present. We also give the two-graviton singlet law under explicit gap and matching hypotheses. These assumptions affect even the power of time.

For one regular neutral channel with threshold number kernel proportional to $\omega^{m-1}\sqrt{E-\omega}$, the deep-window flux scales as $E^{m+3/2}$. Here $E$ is ADM energy above extremality and $\omega$ is the **total** radiated energy in one event. The typical and mean excess masses scale as $t^{-1/(m+1/2)}$. Below we compute the coefficients and the evolving spectrum, including the distribution over masses. For a massless scalar $m=D-2$. For a regular local quadrupole-pair graviton channel $m=2D+4$. The stochastic regime has an energy cutoff and order-one random fractional losses. No crossing of the lower spectral edge is predicted. The law cannot be used to decide the fate beyond the window.

## 1. Physical energy, throat and temperature

Use units $\hbar=c=k_B=1$, $d=D-2$, and let $\Omega_d$ be the area of the unit $d$-sphere. Write $K=d\Omega_d/(16\pi G_N)$. With $h(\psi)=2M/r^{D-1}$ as in the question and the asymptotic Einstein normalization, the ADM mass is $\mathcal M=2KM$ by [Bueno et al., Eqs. (5.36)–(5.37)](https://arxiv.org/pdf/2609.07801#page=27). Thus $M-M_0=E/(2K)$ if $M$ is the integration parameter, and one uses $E$ directly for an ADM mass convention. All time and frequency normalizations below refer to infinity.

Put $F=(D-1)h-2\psi h'$ on the horizon branch $\psi=r^{-2}$. Then $\mathcal M=K r^{D-1}h$, $\mathcal M'=Kr^{D-2}F$ (radial derivative here) and $T_H=r F/(4\pi h')$ from the surface gravity. At $F_0=0$, $dF/dr=2\Delta_0/r_0$. It follows that
$$
 L_2^2=\frac{h'_0}{\Delta_0},\qquad
 T_H'(r_0)=\frac1{2\pi L_2^2},\qquad
 E_{\rm cl}=2\pi^2 C T_H^2+o(T_H^2),\qquad
 C=\frac{2K r_0^{D-3}(h'_0)^2}{\Delta_0}.
$$
The double zero of the extremal metric gives $f=(r-r_0)^2/L_2^2+\cdots$. For example $h=\psi/(1-\ell^2\psi)$ gives $r_0^2=\ell^2(D-1)/(D-3)$ and $L_2^2=r_0^2/(D-3)$. This uses the particular Hayward-type resummation just displayed.

Use the genus-zero Schwarzian normalization $E_{\rm br}=1/C$, $\rho(E)\propto e^{S_0}\sinh(2\pi\sqrt{2CE})$ on $E>0$. Its canonical mean is $2\pi^2 C T^2+3T/2$ by Laplace transformation. In the deep quantum regime $CE\ll1$, the final-state continuum has square-root threshold. The canonical mean, the classical horizon formula, and an individual black hole's instantaneous microcanonical energy are different quantities. We use the latter in the decay kernel. The calculations require a continuum of accessible final states, weak coupling to an empty outgoing bath and low frequencies compared with geometric matching scales.

## 2. A normalized neutral channel

Assume a real massless minimally coupled scalar, no extra throat mixing, and a transparent asymptotically flat exterior except for the ordinary potential of the metric. Its $s$ wave reduces at leading order to a massless field on AdS$_2$ with standard dimension one. Its small-frequency absorption probability is
$$
 {\cal P}_0=g_d\omega^d,\qquad g_d=\frac{\Omega_d^2 r_0^d}{(2\pi)^d}
$$
to leading order. One way to see the normalization is the area law of [Das, Gibbons and Mathur](https://arxiv.org/abs/hep-th/9609052). A unit incident plane wave averaged on the $d$-sphere has radial function $2^\nu\Gamma(1+\nu)J_\nu(\omega r)/(\omega r)^\nu$ with $\nu=(d-1)/2$. It approaches one in the overlap region. The regular zero-frequency solution there is constant because $(r^d f\phi')'=0$. The ingoing massless throat mode has this same constant leading boundary amplitude. Matching the incoming part of the large-radius Bessel function to horizon flux gives the ratio $2\pi(\omega r_0)^d/[2^{d-1}\Gamma((d+1)/2)^2]$, equal to the expression above. This matching assumes an overlap region and no additional zero-energy resonance. The factor in four dimensions is $4r_0^2$.

Write $x=2\pi\sqrt{2CE}$, $y=2\pi\sqrt{2C(E-\omega)}$. Matching the dimension-one Schwarzian two-point function to this partial wave gives the microcanonical power per unit frequency
$$
 \frac{dP}{d\omega}(E,\omega)=
 \frac{g_d}{2\pi}\omega^{d+1}
 \frac{\sinh y}{\cosh x-\cosh y}\;{\bf1}_{0<\omega<E}. \tag{1}
$$
This is the dimension-one throat factor of [Brown, Iliesiu, Penington and Usatyuk, Eq. (3.38)](https://arxiv.org/pdf/2411.03447#page=37), with the exterior matching redone in $D$ dimensions. In the Schwarzian matrix element the two gamma-pair factors reduce by $|\Gamma(1+iz)|^2=\pi z/\sinh(\pi z)$ with $z=(x\pm y)/(2\pi)$. Their numerator is proportional to $E-(E-\omega)$, their denominator to $\cosh x-\cosh y$, and the final density supplies $\sinh y$. The overall normalization is fixed by the semiclassical limit $x,y\gg1$, $x-y\simeq\omega/T_H$. There the quotient tends to $1/(e^{\omega/T_H}-1)$ and the total power is $g_d\Gamma(d+2)\zeta(d+2)T_H^{d+2}/(2\pi)$. Matching uses a band where $1/C\ll T_H\ll 1/r_0$ when present, or the equivalently normalized low-energy absorption coefficient. Formula (1) is leading order in the throat and low-frequency reduction, not an exact finite-frequency greybody factor.

For $CE\ll1$ the quotient is $\sqrt{E-\omega}/(\pi\sqrt{2C}\,\omega)$ times $1+O(CE)$ uniformly on the interior, by factoring the difference of the two even power series. Hence the **number** spectrum $k_E=(dP/d\omega)/\omega$ is
$$
 k_E(\omega)=\kappa\,\omega^{m-1}\sqrt{E-\omega}\,{\bf1}_{0<\omega<E}
 [1+O(CE)],\quad
 m=d,\quad \kappa=\frac{g_d}{2\pi^2\sqrt{2C}}. \tag{2}
$$
This result has no adjustable enhancement of the temperature. For comparison the semiclassical continuous scalar law would give $-\dot E\propto E^{D/2}$ and $E\propto t^{-2/(D-2)}$. The low-energy stochastic law below gives $E$ of order $t^{-2/(2D-3)}$.

## 3. What can be inferred in the pure metric theory?

Spherical JT gravity has boundary fluctuations and no outgoing spherical graviton oscillator. The Schwarzian density counts final states. It cannot supply the higher-dimensional transition matrix element. In an inclusive golden-rule calculation, after imposing the charge and rotation selection rules, each one-event rate has the form
$$
 k_{E,i}(\omega)=\rho_i(E-\omega)\,\mathcal J_i(E,\omega).
$$
The index includes the final sector. The matching weight includes phase space, matrix elements averaged over the initial states, all degeneracies and any integrals at fixed total $\omega$. A shifted threshold in $\rho_i$ matters. The normalization of $\rho$ cancels against that in the squared matrix element. A regular singlet threshold with $\rho\sim c\sqrt{E-\omega}$ and $\mathcal J\sim a\omega^{m-1}$ gives (2) with $\kappa=ca$, up to relative $o(1)$ when this matching is uniform. Different independent channels add. Among such simultaneous thresholds the smallest $m$ dominates as $E$ decreases.

There is an explicit ambiguity **even with the entire spherical reduction fixed**. This goes beyond the unspecified number of test fields. [Bueno et al., §6](https://arxiv.org/pdf/2609.07801#page=34) distinguish their spherical calculation from the non-spherical sector. We give a family of invisible terms in the resummed action.

Regard the Weyl tensor $W$ as a map on two-forms, using the metric to raise its second pair of indices. On a spherical warped product with two-dimensional base and round $d$-sphere its three blocks on base, mixed and vertical two-forms have eigenvalues $c_i w$ with
$$
 c=(-d,1,-2/(d-1)),\qquad N=(1,2d,d(d-1)/2).
$$
Indeed the purely base and purely vertical blocks are scalars on their respective two-forms by two-dimensionality and the round warped-product curvature formula. The mixed block has the form $B_a{}^b\delta_i{}^j$, with $a,b$ base indices. The vanishing base partial Ricci trace forces $B$ to be scalar and gives the first ratio. The vanishing angular trace gives the last. Other blocks vanish by the warped-product formula. This works for time-dependent spherical metrics as well.

Set $s_j=\sum N_i c_i^j$, $p_j=\mathrm{tr}(W^j)$. For $d\ge3$, $s_2>0$ and $s_3=-d^3+2d-4d/(d-1)^2<0$. Define the curvature polynomial and the action perturbation
$$
 P=\prod_{i=1}^3\left[p_2 W-c_i(s_2/s_3)p_3 I\right],\qquad
 \delta I_\alpha=\alpha\int d^D x\,\sqrt{-g}\;\mathrm{tr}(P^2).
$$
On any such metric $p_j=s_j w^j$ and $P=0$ including at $w=0$. The order-18 invariant and its first variation vanish identically there even for non-spherical test variations. Adding it to the order-18 density preserves the spherical equations, the full spherical reduction, extremal Wald entropy and Schwarzian coupling. It also leaves the quadratic action about flat space unchanged. This uses the freedom of higher-curvature densities invisible on the spherical ansatz, consistent with the quasi-topological spherical condition in [Bueno, Cano and Hennigar](https://arxiv.org/abs/1909.07983). It makes no assertion of a unitary ultraviolet completion for arbitrary $\alpha$.

In contrast, the Hessian contains $2\mathrm{tr}[(\delta P)^2]$ in the corresponding quadratic form. At a point with $w\ne0$ take a local high-frequency metric perturbation with null wave covector along the time and one angular direction, and transverse traceless polarization $e$ on two other angular axes. This tests a physical tensor polarization. Such a point exists, for example on the Hayward product throat since $L_2\ne r_0$ in $D>4$ and a product of two constant-curvature spaces here has zero Weyl only for opposite equal-magnitude curvatures. To principal order the Ricci variation is zero by transversality, zero trace and nullness. The nonzero curvature components have the form $\delta R_{a i b j}\propto k_a k_b e_{ij}$, now with $a,b$ along the time and propagation axes. Each diagonal block is traceless, so $\delta p_2=\delta p_3=0$ to that order. The derivative of $P$ kills the off-block entries since the divided difference between distinct roots is zero. Within block $i$ it multiplies $\delta W_{ii}$ by
$$
 (s_2 w^2)^3 w^2\prod_{j\ne i}(c_i-c_j).
$$
The time-polarization and propagation-polarization diagonal blocks are nonzero multiples of $e$ with opposite metric signs. In the trace of the square both contribute positively. Thus the change of the radiative principal quadratic form is nonzero even on an Einstein null wave. In particular it does not just multiply the Einstein wave symbol by a scalar.

This construction changes the wave operator needed for matching while preserving all the stated spherical input. It does not by itself calculate a change in any particular leading greybody coefficient. The statement supplies neither a choice of the non-spherical action nor a universality theorem eliminating it. If extra neutral probes are admitted, one versus two free real scalar species already changes the leading scalar power by an exact factor of two at fixed background in the probe limit.

### A conditional graviton result

For a singlet initial black hole with only singlet residual states accessible below an angular excitation gap, a single graviton is forbidden. Graviton partial waves carry nontrivial rotation representations. Two can form a singlet. Suppose further that the leading amplitude is local in the two radiative tidal tensors, with a finite, nonvanishing coefficient after integrating out virtual modes, no additional soft pole and no lighter channel. Each external linearized curvature costs two derivatives. Combining $\omega_i^4$ in the squared amplitude with $d^{D-1}k_i/(2\omega_i)\propto\omega_i^{D-3}d\omega_i\,d\Omega$ gives the unordered pair event density
$$
 R_E(u,v)=A\,u^{D+1}v^{D+1}\sqrt{E-u-v}\;{\bf1}_{u,v>0,\,u+v<E}.
$$
Here $A$ includes the angular integral, state normalization and identical-particle factor, with integration over the full triangle. Convolution at fixed $\omega=u+v$ gives
$$
 m=2D+4,\qquad\kappa=A\,B(D+2,D+2).
$$
The observable **individual** graviton number spectrum instead is
$2A B(D+2,3/2) u^{D+1}(E-u)^{D+5/2}$ on $0<u<E$. Its energy integral agrees with the event power. As a check the resulting four-dimensional power is proportional to $E^{27/2}$, the exponent of [Brown et al., Eq. (3.79)](https://arxiv.org/abs/2411.03447) for the different RN problem. We do not import their matching coefficient. The angular gap, the absence of other light modes and the regular two-tidal-tensor coupling are extra assumptions. A calculation of $A$ in a specific pure metric completion would need the rotating sectors and the normalized non-spherical response of that completion.

## 4. The evolving spectrum and mass

Take the leading homogeneous kernel (2). Put
$$
 p=m+1/2,\quad b=\kappa B(m,3/2),\quad
 \lambda(E)=bE^p,\quad P(E)=b\frac{m}{m+3/2} E^{p+1}. \tag{3}
$$
These are respectively the event rate and energy flux, by integration against $1$ and $\omega$. They apply to finite positive $m$. The remaining energy fraction $U$ after one event has the beta law with parameters $(3/2,m)$. For weak, incoherent and well-separated emissions the Markov evolution of the energy law $q_t$ is
$$
 \partial_t q_t(E)=\int_E^\infty q_t(x)k_x(x-E)\,dx-\lambda(E)q_t(E).
$$
This equation is understood weakly to retain the initial no-event atom. In particular
$\partial_t\langle E\rangle=-\langle P(E)\rangle$.
Inserting the mean energy inside the power would give an incorrect coefficient. The exact finite-time path construction for this kernel from $E_0>0$ is
$$
 t_0=0,\quad t_{j+1}=t_j+\xi_j/(bE_j^p),\quad
 E_{j+1}=U_j E_j,\quad
 \mathcal M(t)=\mathcal M_0+E_j\quad (t_j\le t<t_{j+1}),
$$
where the $\xi_j$ are independent unit exponentials and the $U_j$ independent copies of $U$, independent also of the $\xi_j$. The integration parameter $M(t)$ follows by division by $2K$. The rate is bounded above by the initial rate and every $U$ lies in $(0,1)$ almost surely. Hence there is no finite-time arrival at or below zero in the continuum model. A single jump **can** reach the nonperturbative window. The physical prescription stops there. Since the final-state density itself is unreliable at that edge, integrated continuum estimates require $E\gg E_{\rm np}$, with $E_{\rm np}$ of order $T_{\rm np}$. The fractional probability assigned to $E'<E_{\rm np}$ in the model is $O((E_{\rm np}/E)^{3/2})$ per event. No claim about the microscopic spectrum there follows.

For any current energy distribution the event power spectrum is
$$
 \overline{\mathcal P}_t(\omega)=\kappa\omega^m\int(\,E-\omega\,)_+^{1/2}q_t(dE). \tag{4}
$$
For a pair one instead averages the individual spectrum in §3 times the observed frequency when counting individual quanta. Equations (3)–(4) include the initial transient. The same master equation with the corresponding rate and normalized transition law works for (1) before the homogeneous limit.

### Closed coefficients for the similarity regime

Here we prove an attractor formula extending the type of evolution studied for charged holes by [Biggs](https://arxiv.org/abs/2503.02051). Consider first the ideal homogeneous kernel down to zero. In log time $\tau=\log(t/t_*)$ for $t_*>0$, $Z=bt E^p$ has generator
$$
 {\cal L}f(z)=zf'(z)+z\left(\mathbb E f(zU^p)-f(z)\right).
$$
Between jumps it grows exponentially and at jumps is multiplied by $U^p$. Define
$$
 \phi(s)=\mathbb E U^{ps}=\frac{B(3/2+ps,m)}{B(3/2,m)},\qquad
 \ell=-\phi'(0)=p[\psi_{\rm digamma}(m+3/2)-\psi_{\rm digamma}(3/2)].
$$
There is a unique invariant probability $\pi$ on $z>0$ and convergence to it with all fixed positive moments. For detail take $V=z^a+z^{-r}$, $a>0$, $0<pr<3/2$. For a power $z^s$ the drift is $s z^s-(1-\phi(s))z^{s+1}$. The negative terms at the two ends imply $\mathcal LV\le-cV+C_1$ for some positive constants, giving a geometric drift bound over a unit step by integration. Localization is justified by the deterministic upper envelope $ze^\tau$ over a step from $z$ and the finite negative jump moment. Every compact interval $[l,h]\subset(0,\infty)$ is small for the unit step. Restrict to exactly one jump in the middle third of the step. The final value $ezU^p$ has a uniformly positive density on any closed subinterval of $(0,el)$ away from zero. The waiting and survival factors have a uniform positive lower bound since rates before the jump exceed or equal $l$ and throughout are at most $eh$. Thus [the Harris drift and minorization theorem](https://arxiv.org/abs/0810.2777) applies to the skeleton. The invariant law is invariant at all times by commutation and uniqueness. The drift bound over the remaining fraction of a step gives convergence in continuous time, with $a$ chosen as large as needed. Starting at a fixed energy at time zero gives the required moments at any fixed $t_*>0$ by Poisson domination.

Let $M_s=\int z^s\pi(dz)$ for $s\ge0$. Stationarity gives
$$
 M_{s+1}=\frac{s}{1-\phi(s)}M_s,\qquad
 M_0=1,\quad M_1=1/\ell,\qquad
 M_s=\frac{\Gamma(s)}{\ell}\prod_{j=0}^{\infty}
 \frac{1-\phi(s+j)}{1-\phi(1+j)}\quad(s>0). \tag{5}
$$
The first moment uses $s\downarrow0$. To verify the product, divide the $n$ recurrences starting at $s$ by those starting at $1$. Log convexity of moments and $M_{n+1}/M_n\sim n$ give $M_{s+n}/M_{1+n}\sim n^{s-1}$ by bounding the secant slopes between adjacent integer slopes on either side. The gamma ratio has the same asymptotics, giving (5). Also $\phi(j)=O(j^{-m})$ with consecutive fixed-shift differences $O(j^{-m-1})$ by the beta formula. The integer moments determine the distribution, for the recurrence bounds them by a constant times $n!$ times a fixed exponential in $n$.

Write $L=(bt)^{-1/p}$, $y=\omega/L$. The resulting late similarity laws are
$$
 \begin{aligned}
 \langle\mathcal M\rangle-\mathcal M_0 &\sim L M_{1/p},\\
 \operatorname{sd}(\mathcal M)&\sim L\sqrt{M_{2/p}-M_{1/p}^2},\\
 \overline P(t)&\sim (b/p)L^{p+1}M_{1/p},\\
 \overline{\mathcal P}_t(Ly)&\sim\kappa L^p y^m\int(z^{1/p}-y)_+^{1/2}\pi(dz)\quad (y>0).
 \end{aligned}
$$
The flux follows directly from (3) and (5). The scalar and conditional pair mean excess energy exponents are respectively $2/(2D-3)$ and $2/(4D+9)$. The width is of the same order as the mean, in contrast to a smooth mass trajectory. Large fractional energy jumps, a moving spectral endpoint and a fluctuating mass distribution are qualitative effects.

The mathematical limit is an intermediate approximation to a physical hole only if memory of the initial energy has decayed while $E_{\rm np}\ll L\ll 1/C$ and the relevant matching hierarchies still hold. A finite physical window need not reach the attractor. Neither this argument nor an extrapolation of a continuous evaporation equation determines the endpoint.

## 5. Reproduction checks

[The program](verify.py) evaluates the Hayward heat coefficient independently by radial finite differences, tests the Weyl polynomial roots and nonzero slopes, integrates the scalar flux and checks the two thermal limits. The event simulation uses independent exponential waiting times and beta fractions, with no input from (5). The table compares predicted and simulated moments of $E/L$ at the last dimensionless time $btE_0^p=10^{100}$, with 120,000 paths per entry and $E_0=1$. The standard error of a sampled mean is about 0.00075–0.00084. This very large last time tests the mathematical limit only.

| $m$ | mean from (5) | simulated mean | sd from (5) | simulated sd |
|---:|---:|---:|---:|---:|
| 3 | 0.457518 | 0.455448 | 0.290009 | 0.289309 |
| 4 | 0.425307 | 0.425642 | 0.272816 | 0.273202 |
| 5 | 0.405385 | 0.406300 | 0.265419 | 0.265560 |
| 6 | 0.390517 | 0.390341 | 0.261848 | 0.261213 |
| 14 | 0.326105 | 0.326744 | 0.257803 | 0.257958 |

[Raw stdout](check_output.txt) also shows the finite-time samples at $10^8$ and $10^{17}$. At $m=14$ the standard deviation at the first time is only 0.21923. Slow convergence is relevant to interpreting a restricted temperature window. These numerical checks test the formulas, with no simulation of the unknown gravitational matching problem.

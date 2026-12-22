# PC-3957 · A pulse-defined quantum clock in a constrained weak field

**Partial construction.** We establish the clock marginal for a stationary commuting source in a specified finite-clock model. The linearized static constraints determine the redshift. We assume the clock Hilbert space and its phase measurement. We do not derive their full quantum record algebra or a radius-changing physical instrument from the gravitational symplectic form.

[Aharonov et al. (1990), Eqs. (19)–(20)](https://doi.org/10.1103/PhysRevLett.64.2965) already use different shell radii to control proper-time evolution and coherent recombination. [Móller et al. (2024), Sections 2.4–2.5](https://quantum-journal.org/papers/q-2024-02-12-1248/) already treat operationally defined events in superposed shell geometries. The addition here is a finite-radius reference protocol with two signal legs, an explicit cancellation of the variable travel delay and of the slicing endpoint contributions, and a finite-bandwidth clock response with a tail bound. The interference extension requires extra apparatus assumptions.

Use $c=\hbar=1$, signature $-+++$ and keep first order in weak fields. The example uses stationary, narrow source packets, slow matter, a light test apparatus and ideal timing signals. We separate these approximations from linearization. The aim is a controlled sector in which all the indicated records are defined, without identifying independently gauge-fixed canonical wave functions.

## 1. Physical apparatus and reduction

Consider an almost spherical, transparent thin material shell of fixed rest mass $M$, with two stable radius configurations $R_1,R_2$. Its radial collective coordinate is prepared in $b_1|1\rangle+b_2|2\rangle$. In this notation $|s\rangle$ is a packet localized at the **material radius** $R_s$, determined e.g. by circumference. The distributions of the matter constituents are spatially different. A symmetric trap or internal supports hold the configurations over the measurement time. Use orthogonal, negligible-overlap packets, negligible tunnelling and velocities, and suppress shape excitations. A two-position degree of freedom with no transitions during the interrogation is the ideal limit. At leading order the stress tensor of each stationary mass distribution is conserved in the background. Stresses balancing its own weak gravity are of relative order $GM/R_s$ and affect the metric at the next order. Other support masses can be included as common calibrated backgrounds or taken negligible.

The clock sits at the center, a worldline defined by the spherical apparatus. A station at fixed large radius $D>\max R_s$ emits two inward radial light markers at separation $T$ on its local reference clock. A common start marker sets the central pointer to its prepared state. The next marker gates its measurement. These are intersections of worldlines with signal fronts, independent of how one labels spacelike slices. A pulse has negligible stress energy here. The state just after the first reception is the input state on this relational section. A finite signal duration can be included by averaging the resulting effects over emission jitter. Orthogonal trigger records of the radius, if retained by a real apparatus, suppress interference in a later source measurement. They do not alter the unconditional clock calculation.

In the nonradiative scalar sector one representative of the constraint solution for static slow matter is

$$
ds^2=-(1+2\Phi)dt^2+(1-2\Phi)d{\bf x}^2,\qquad
\nabla^2\Phi=4\pi G\rho,\qquad \Phi(\infty)=0.
$$

Indeed the linearized $00$ Einstein tensor is $2\nabla^2\Phi$, the $0i$ components vanish and with equal scalar potentials the remaining static components vanish to this order. The physical spatial coordinates used to specify the zeroth-order source need only agree with the representative coordinates at zeroth order when evaluating the first-order potential. In particular, with $P_s=|s\rangle\langle s|$,

$$
\widehat\rho_S(r)=\sum_s P_s\, M\frac{\delta(r-R_s)}{4\pi R_s^2},
\qquad
\widehat\Phi_S(r)=\sum_s P_s\frac{-GM}{\max(r,R_s)}.
$$

One can start with smooth narrow layers. The radial flux jump and regularity at the origin give the displayed limit. This is an operator-valued solution, without sourcing a single potential by the average density. There is no independent longitudinal graviton oscillator to put into a separate tensor factor.

To see how the clock enters the *same* reduced model, take its mass density to be $w_C({\bf x})(m_C+H_C)$ with a normalized compact profile well inside both radii and a finite internal Hamiltonian. Use commuting static densities during the free interval. The reference station can likewise be given a localized density with internal energy. Eliminating the potential from the Newtonian energy gives

$$
H_{\rm red}=H_{\rm bare}
-\frac G2\int\frac{\widehat\rho({\bf x})\widehat\rho({\bf y})}
{|{\bf x}-{\bf y}|}\,d^3x\,d^3y .
$$

This follows by stationarity of $\int[\rho\Phi+|\nabla\Phi|^2/(8\pi G)]$ in $\Phi$. The cross term appears **once**, giving $-GM(m_C+H_C)\sum_s P_s/R_s$. The rest-mass term acts on the source. Its internal-energy partner entangles clock and source. The exterior reference Hamiltonian acquires the common factor $1-GM/D$. Radius-dependent source energies, including self-binding $-GM^2/(2R_s)$ for the ideal shell, may produce additional source phases. These commute with $P_s$. An independent source Hamiltonian containing the same clock interaction must not be added again.

We work to leading order in the test-apparatus hierarchy. For profiles of radii $\ell_a$ require their compactnesses $G(m_a+\|H_a\|)/\ell_a$ and their potentials at the other devices to be small compared to the retained shell field. Common self terms can also be included in isolated clock spectroscopy before choosing the clock levels. In this hierarchy the test-device corrections to rates are bounded in order by the sum of those compactnesses, denoted $\epsilon_{\rm app}$. The source density term and its coupling to internal energy are retained. Taking the apparatus small in gravitational influence does not replace the pointer or the source by classical data.

## 2. The two events and the reduced propagator

Write $\mu=GM$ and $\epsilon=\mu/\min R_s$. The reference rate relative to the static time normalized at infinity is $N_D=1-\mu/D$. The central rate is $N_s=1-\mu/R_s$. Every radial ray in branch $s$ has the same travel time in static coordinates,

$$
\mathcal D_s=\int_0^D(1-2\Phi_s(r))\,dr
=D+2\mu[1+\log(D/R_s)]
$$

to first order for endpoints at the stated coordinate positions. Changing from coordinate to circumferential endpoint radii changes the constant offset, which cancels below. Choose zero static time for the first emission. Reception times are $\mathcal D_s$ and $\mathcal D_s+T/N_D$. Thus

$$
\tau_s=T\frac{N_s}{N_D}
=T[1-\mu/R_s+\mu/D]+O\big(T(\epsilon^2+\epsilon_{\rm app})\big).
\tag{1}
$$

A packet width $\sigma_R$ adds a rate uncertainty of order $\mu\sigma_R/R_s^2$ for support away from zero. Recoil, relative velocities, packet motion and trigger jitter are taken negligible in this benchmark. The pulse delays are branch dependent even at first order. A constant delay cancels because *both* endpoints are transformed.

Equivalently one can use the reading of the exterior station as evolution parameter. To the above accuracy its rate is a scalar on the two packets. The reduced Hamiltonian divided by that rate has a clock term $\sum_s P_s\otimes(N_s/N_D)H_C$, plus a diagonal source term. An ideal reference pointer with conjugate energy $p$ gives the same result by solving the single reduced time constraint $(N_Dp+H_{\rm rest})\Psi=0$ for its translations, where $H_{\rm rest}$ excludes the reference energy. This is a choice of time parameter after solving the spatial and metric constraints. It introduces no new local gravitational mode. The static delay from emission to the initial section is diagonal and commutes with the free generator, so transferring the initial section to reception leaves the interval propagator unchanged. Preparation and later recombination phases can be included in $\theta_s$.

On $\mathcal H_{\rm red}=\mathbb C^2\otimes\mathbb C^d$ the map between the two records is therefore

$$
U_T=\sum_s e^{-i\theta_s}P_s\otimes e^{-iH_C\tau_s}.
\tag{2}
$$

The source phases are accumulated with the same apparatus section convention, e.g. for static source energies $E_s$ the free part is $E_s T/N_D$. Source rotations refer to rotations of the *physical* radius states, including their constrained fields, with a common apparatus phase reference. They are not rotations of bare matter at fixed metric. The clock marginal below does not need these rotations. Equations (1) and (2) may retain phase accumulation without expanding the exponential, provided the neglected time errors times the relevant spectral bandwidth are small. A norm error in a unitary changes any output event probability by at most twice that error, and $\|e^{-iH_C t}-e^{-iH_C t'}\|\le\|H_C\||t-t'|$.


## 3. Probability law and classical limit

Use levels $E_k=2\pi k/P$ for $0\le k<d$, and the phase readout
$F(dt)=|t)(t|\,dt/P$ on $[0,P)$, with $|t)=\sum_k e^{-iE_k t}|k\rangle$. Integration gives the identity. Initialize the clock in $|0)/\sqrt d$, with the round ket meaning zero phase. For the operational claim restrict $Q$ to effects diagonal in the radius label, including $Q=I$. The adopted clock measurement and (2) give, for $A_s(t)=(Pd)^{-1/2}\sum_k e^{iE_k(t-\tau_s)}$,
$$
p(t)=\sum_s |b_s|^2 |A_s(t)|^2
=\sum_s |b_s|^2
\frac{\sin^2[\pi d(t-\tau_s)/P]}
{Pd\sin^2[\pi(t-\tau_s)/P]} . \tag{3}
$$

**Conditional extension.** At a common station time after the later stop assume frozen clock storage, and normalized apparatus states $|g_s\rangle$ including both trigger times, emitted fields and any which-radius environment. Suppose the only residual action on the clock is (2) and these records do not resolve its internal level. Then the outgoing state has branches $b_se^{-i\theta_s}|s\rangle|g_s\rangle e^{-iH_C\tau_s}|0)/\sqrt d$. Include any accumulated storage, source transport and reference phases in $\theta_s$. Tracing out the records gives the hypothetical common-readout density
$$
p(Q,t)=\sum_{s,u} b_s b_u^*e^{-i(\theta_s-\theta_u)}
  Q_{us}\langle g_u|g_s\rangle A_s(t)A_u(t)^* .
$$
An apparatus resolving the arrival times can make the records orthogonal. Then no rotation of the source alone restores the cross term. For a hypothetical coherent analyser use rows $(e^{i\vartheta_1},\pm e^{i\vartheta_2})/\sqrt2$ on the two radius branches at that same final time. The cross term contains the phase $\vartheta_1-\vartheta_2-\theta_1+\theta_2+\arg\langle g_2|g_1\rangle$ in addition to the input and clock phases. The ideal example takes equal records and $\vartheta_s=\theta_s$. A conditional eraser with effect $G$ replaces the overlap by $\langle g_u|G|g_s\rangle$ including its diagonal success factors, with normalization only after summing the successful outcomes. An unconditional unitary on orthogonal records alone cannot implement this erasure. We do not construct an analyser or eraser from the linearized constraints. Only (3) is needed for the clock readout.

The removable singularity is interpreted by continuity. A common coherent analyser with nonzero record overlap can in principle reveal a cross term. Ignoring the source gives a mixture of translated response functions, generally different from a single response shifted by an average potential. The analogous ideal elapsed-time observable in this sector is $\sum_s\tau_sP_s$ and its spectral probabilities are the two weights. Equation (3) specifies the actual finite clock noise.

For elapsed time rather than phase choose a period longer than the known interval range and fix an unwrapping window. Alternatively subtract the known reference advance and read the small signed residual within a single period. The chance of circular error exceeding $0<\eta<P/2$ on one branch is at most $1/[d\sin^2(\pi\eta/P)]$. Thus the response is an approximate identity, and a localized classical source gives a point at its ordinary proper time in the ideal-resolution limit. At finite bandwidth the same branch gives exactly the calibrated classical-interval response. The mathematical sharp-clock limit should be taken within the hierarchy, e.g. restoring $\hbar$ in the levels and taking $d\to\infty$ with $\hbar d$ bounded and with rate errors below the desired resolution. It would be inconsistent to grow clock gravitating energy without bound at fixed geometry.

## 4. Agreement under slicing changes

Here is a direct check that the reduced operator is an observable on gauge orbits, including the endpoints. Let $X(\lambda)$ be the receiving material worldline and use a parameter with the two reception events marked. The time functional on each stationary history is

$$
\tau[g,X]=\int_0^1\sqrt{-g_{\alpha\beta}(X)\dot X^\alpha\dot X^\beta}\,d\lambda .
$$

Both marks are defined by null propagation from the reference worldline at fixed reference readings. A change of spacetime chart pushes the entire worldline and both null segments to their images. It preserves intersections, the emission readings and the pullback of the metric. In infinitesimal passive coordinates $x'=x+\xi$, with $h'=h-\partial\xi-(\partial\xi)^T$ using lowered indices and $X'=X+\xi(X)$, the metric contribution to the variation of $g(\dot X,\dot X)$ is $-2\dot X^\mu\dot X^\nu\partial_\mu\xi_\nu$. The embedding contribution is its opposite. The signal legs transform by the same rule. This covers smooth linearized lapse and shift changes that keep the physical apparatus data fixed. Finite background chart changes require pulling back the background as well. Transformations that change the actual boundary clock or emission protocol are different experiments.

In particular take a genuinely tilted slicing $t'=t+\xi^0_s(t,r)$, $r'=r$, vanishing at the station, with a timelike time gradient. At the center the clock integrand becomes
$1+\Phi_s(0)-\partial_t\xi^0_s$.
The new endpoint separation includes $+\xi^0_s(t_1,0)-\xi^0_s(t_0,0)$, cancelling the integrated derivative. A computation holding the coordinate endpoints fixed misses that term. The argument allows branch-dependent changes, since both the lapse and the endpoints are then functions of the same commuting source projectors. The equality is an operator equality before taking expectations.

The cancellation proves invariance of the two elapsed times and thus of (3) in the adopted apparatus model. Clock preparations, effects and any conditional analyser must be referred to matched material sections. A basis change $W_i,W_f$ at the endpoints represents the assumed evolution by $W_fU_TW_i^\dagger$, with corresponding transformation of states and effects. This elementary covariance is conditional on a single record model. It does not prove gauge invariance for independently quantized radius-changing effects.

The [linearized-gravity discussion of gauge dependence](https://arxiv.org/abs/2103.08044) and [time and causality review](https://arxiv.org/abs/2609.22890) motivate this distinction. [Torre and Varadarajan](https://arxiv.org/abs/hep-th/9811222) show why generic spacelike embeddings cannot simply be represented by unitary functional evolution on one ordinary Fock space. No such step is needed. Only the finite set of relational degrees of freedom is quantized after reduction, and representatives of the constraints reconstruct spacetime fields in a chosen chart. This construction does not provide a functional evolution for propagating quantum fields or noncommuting, rapidly moving sources. [Quantum clock comparisons](https://arxiv.org/abs/2209.07638) and [the gravitational influence of clock energies](https://arxiv.org/abs/1507.01955) are relevant precedents.

## 5. Reproducible test

[The check](verify.py) integrates the central lapse and the transformed incoming null rays with $t'=t+\mu(1-r^2/D^2)^2\,2\sin(.41t+.17)$ in dimensionless units. It uses the metric with linear coefficients but performs the square roots and coordinate changes without expanding them, to test the order of the approximation. Those higher powers are not second-order gravity predictions.

For $T=63,D=9,R_1=1,R_2=2,\mu=.0004$ the first-order intervals are $62.9776$ and $62.9902$. The transformed and original integrals agree to $10^{-11}$ or better, while fixing the old coordinate endpoints gives spurious changes about $0.000263$. Halving $\mu$ reduces the linearization error by about a factor four. A separate 24-level matrix exponential with a one-unit phase period and 4096 outcome bins checks the marginal, normalization and coherent joint formula. Here each bin is a discrete covariant phase sample, with the known whole-cycle reference advance restored separately. In the auxiliary model with equal gating records the phase-compensated plus probability is about $.91338$ for the specified superposition, versus $.5$ for its dephased counterpart. [Full output](check_output.txt) also tests the sharp-clock concentration. These are dimensionless consistency checks, without an experimental sensitivity claim.


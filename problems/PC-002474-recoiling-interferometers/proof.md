# Two closed splitters in harmonic gauge

Use $c=\hbar=1$, signature $-+++$, $g=\eta+\kappa h$, $\kappa^2=32\pi G$. We work to linearized-field exchange order with prescribed branch histories. A useful feature of closing each apparatus locally is that the nominal dipole-dipole signal can disappear.

## Exactly conserved source model

Two identical labs have centers 0 and $D$ on the x axis. In each the probe of mass $m$ moves to $+a_i(t)$ relative to its center and an equal recoil carriage moves to $-a_i(t)$, controlled by a local qubit $i=0,1$. Start at a common nonzero separation parameter $a_0$, keep branch zero there, and smoothly ramp branch one to $a_1>a_0$, hold for $T$, then reverse the ramp with zero endpoint velocities. Use smooth switches flat at both ends. Choose a radial nonnegative unit-integral profile $f$ of radius less than $a_0$, with the labs disjoint even at maximum extent. For each center pair write $f_p=f(\mathbf x-X_p(t)\hat x)$, $F_p=\int_{-\infty}^x f_p(x',y,z)\,dx'$ and use the symmetric source
$$T^{00}=\sum_p m f_p+\rho_{\rm frame},\quad
T^{0x}=\sum_p m\dot X_p f_p,\quad
T^{xx}=\sum_p m(\dot X_p^2 f_p-\ddot X_p F_p).$$
Other components vanish. A stationary branch-independent frame can cover the actuator region. The last term is the actuator stress. It is compact because total acceleration vanishes. Differentiation gives $\partial_tT^{00}+\partial_xT^{x0}=0$ and $\partial_tT^{0x}+\partial_xT^{xx}=0$ exactly. This is an idealized slow source with energy transport specified as part of the model. Stress can be made small relative to a positive baseline by slow switching. All controls recombine coherently. Local, nongravitational phases are calibrated out.

## Constraint and readout

For branch $b=ij$ let $J_b=\kappa T_b/2$. Use the common initial static constrained field and incoming radiative vacuum. In harmonic gauge impose the positive-frequency part of $\partial^\mu\bar h_{\mu\nu}=0$ on free physical states and quotient null states, with the common static particular solution understood. The sourced divergence solves a homogeneous wave equation because the source is conserved. In particular differences switched on from zero preserve the constraint. Gauge additions of the form $k_{(\mu}v_{\nu)}$ decouple by integration by parts.

For initial $|++\rangle$ the complete Gaussian prediction after tracing outgoing radiation is
$$4\rho_{bb'}=\exp\{i(J_b-J_{b'})P G_R (J_b+J_{b'})/2
-\tfrac12(J_b-J_{b'})P C(J_b-J_{b'})\}.$$
Products include integration of both arguments. Here $P T=T_{\mu\nu}-\eta_{\mu\nu}T^\alpha{}_\alpha/2$, $G_R=\delta(t-r)/(4\pi r)$, and $C$ is the massless vacuum symmetrized covariance with measure $d^3k/[2|\mathbf k|(2\pi)^3]$ and cosine kernel. The static past is included in the retarded mean. The formula follows by time ordering the linear source exponential: its second Magnus term is the retarded commutator phase, higher commutators vanish, and the vacuum characteristic function of the displacement difference gives the real exponent. Branch differences have compact time support. Equivalently shift the common static solution out and retain its classical phase.

For local phase corrections $\theta_{ij}$ (sum of one-qubit phases), replace each matrix entry by $e^{i(\theta_b-\theta_{b'})}\rho_{bb'}$. The readout after local Ramsey rotations is
$$\langle Y_A Z_B\rangle=2\operatorname{Im}(\rho_{10,00}-\rho_{11,01}),\qquad
\langle X_A\rangle=2\operatorname{Re}(\rho_{10,00}+\rho_{11,01}).$$
These integral formulas include finite ramps. On shell choose $\mathbf k$ along axis 3. Conservation cancels time and 3 components in the saturated propagator, leaving $|T_{11}-T_{22}|^2/2+2|T_{12}|^2$. Thus exactly the two transverse traceless polarizations enter the visibility. Scalar and longitudinal oscillators are not additional bath channels.

## Explicit hold signal and gauge-invariant comparison

At zero frequency $P_{0000}=1/2$. The cross term from the two orderings gives the positive phase rate $G\int\rho_A\rho_B/r$, including the carriages. The same result follows in reduced variables by solving $\nabla^2\Phi=4\pi G\rho$ with decaying boundary conditions and inserting $\tfrac12\int\rho\Phi$ into the Hamiltonian. More generally the linearized retarded metric obtained from the conserved source satisfies all four constraint equations. Solving the constraints and evolving TT data with that same incoming condition gives the same curvature: the difference has zero incoming TT data, source and decaying constraint data, hence is pure gauge (the vacuum TT wave equation has unique evolution and homogeneous scalar/vector Poisson solutions vanish). Pairing the difference with either compact conserved source difference is zero. This establishes equivalence also for the response term during switching.

Discard constant and single-qubit terms. By spherical averaging for disjoint profiles the remaining hold phases are
$$\phi_{ij}=Gm^2 T S(a_i,a_j),\quad
S(a,b)=\sum_{s,t=\pm1}(D+s a+t b)^{-1}.$$
The extensive-in-$T$ part is exact at this order. The retarded kernel has bounded delay on the labs, so at fixed ramps the omitted switching and endpoint terms are bounded independently of $T$. Expanding the convergent geometric series,
$$\delta=\phi_{00}+\phi_{11}-\phi_{01}-\phi_{10}
=24Gm^2T(a_1^2-a_0^2)^2/D^5+O(Gm^2T a_1^6/D^7).$$
Terms through dipole order and all single-lab terms cancel. After local phase centering the pure hold gate is $\exp(i\delta Z_A Z_B/4)$ giving $\langle Y_A Z_B\rangle=-\sin(\delta/2)$ and $\langle X_A\rangle=\cos(\delta/2)$. For actual finite operations use the density matrix above, not these pure-gate values alone. Smooth slow ramps suppress radiation: the spatial stresses have size $O(\tau^{-2})$ for ramp duration $\tau$, supported for time $O(\tau)$ per ramp, and their on-shell Fourier integrals are bounded by $C_N\tau^{-1}(1+|\mathbf k|\tau)^{-N}$ by integration by parts at subluminal speeds. Hence the noise exponent is $O(\tau^{-4})$. Hold times can be chosen much longer than the ramps.

The measurements detect constrained exchange and possibly TT radiation. They cannot identify an independent scalar metric excitation. Frame recoil changes even the leading distance power in this example.

## Regression

Check the exact four-branch difference and approach to the displayed coefficient with rational arithmetic.

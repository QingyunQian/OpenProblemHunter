# Torque cancellation and spin transfer in zero applied magnetic field

Set B₀ = 0 in the laboratory throughout the magnetic calculation. The effective internal field rotates with the body. With applied B₀ the torque also contains (μ × B₀)ᵧ, so its spectrum has an additional auto-spectrum and a cross-spectrum with −dSᵧ/dt. The low-frequency zero and dephasing bound would require a fresh analysis.

## Scope and conventions

Take a rigid nanoparticle of moment of inertia $I$ levitated with its centre fixed at height $d$ above a plane. A stiff trap freezes all but tilt $\theta$ about $y$. The time-averaged angular potential near the operating point is $I\omega_0^2\theta^2/2$ (for example a polarizing field giving curvature $pE_b$ plus an independently adjustable optical spring). Keep the **net curvature** fixed when varying the charges. We neglect micromotion, retardation and centre motion. For example, require $\omega_0 d/c\ll1$, a well-separated translational spectrum, and angular excursions much smaller than one radian. Static image forces and mean torques are compensated. Two independent weak stationary noise sources may be present. The spectra below are two-sided, $S_B(\omega)=\int_{\mathbb R}dt\,e^{i\omega t}\langle B(t)B(0)\rangle$ with means removed.

For $H'=-\theta B$, first-order transition amplitudes squared give the ground-state excitation rate
$$
 \Gamma_\uparrow={S_B(-\omega_0)\over 2I\hbar\omega_0}.
$$
Indeed the oscillator matrix element squared is $\hbar/(2I\omega_0)$ and summing over final bath energies requires the bath to lose $\hbar\omega_0$. The downward coefficient replaces $-\omega_0$ by $+\omega_0$. For classical noise these are equal and $d\langle n\rangle/dt=\Gamma_\uparrow$ in the linear noise model. This is a weak-noise secular rate on times long compared with a bath correlation time and period, short compared with any breakdown of confinement. We specify the baths below, so no equilibrium assumption about an arbitrary patch layer is needed.

## Electric transfer function, including all orders in size

Put charges $q_+,q_-$ at $\pm a(\sin\theta,0,\cos\theta)$ relative to the centre, $0<a<d$. An optional charge at the centre gives a desired fixed total charge. Define $p=a(q_+-q_-)$, $D=a^2(q_++q_-)$, the axial raw first and second moments. For a smooth field the torque starts as $p E_x+D\,\partial_z E_x$, by differentiating the electrostatic energy. With Fourier measure $d^2k/(2\pi)^2$, a boundary voltage $V_{\bf k}$ produces potential $V_{\bf k}e^{i{\bf k}\cdot{\bf x}-kz}$, by Laplace's equation. The exact torque multiplier at zero tilt is
$$
 -ik_x e^{-kd}[p\cosh(ka)-(D/a)\sinh(ka)].
$$
The opposite signs are fixed by the heights. A monopole at the pivot gives no direct torque.

Specify a classical layer with covariance $V_T^2\exp[-r^2/(2\xi^2)-|t|/\tau_e]$ and $V_T^2=k_BT_e/C_{\rm eff}$ for a thermally populated voltage model. The spatial transform is $2\pi\xi^2 e^{-k^2\xi^2/2}$ times the variance. The temporal transform adds $2\tau_e/(1+\omega^2\tau_e^2)$. Integrating $\cos^2\phi$ over the plane angle gives
$$
 S_e(\omega)={V_T^2\xi^2\tau_e\over1+\omega^2\tau_e^2}
 \int_0^\infty dk\, k^3 e^{-2dk-k^2\xi^2/2}
 [p\cosh(ka)-D\sinh(ka)/a]^2. \tag{1}
$$
This expression also applies with measured variance and relaxation time replacing their thermal values. In particular uncorrelated addition of separate multipole heating rates misses a term linear in $pD$.

With $d\nu=k^3e^{-2dk-k^2\xi^2/2}\cosh^2(ka)\,dk$ and $h=\tanh(ka)/a$, write $M=\int d\nu$ and take averages under $\nu/M$. The integral is exactly
$$
 M[(p-D\langle h\rangle)^2+D^2\operatorname{Var} h].
$$
Thus the optimum at fixed $D$ is $p_*=D\langle h\rangle$. For $D\ne0$ the residual is strictly positive by strict monotonicity of $h$. This tuning can be done by transferring charge between the two ends, treating the charges as continuous effective parameters. For $\xi,a\ll d$, the leading optimal dipole is $2D/d$ and the residual fraction relative to $p=0$ is $1/5$. Indeed after $u=kd$ the limiting weight is proportional to $u^3e^{-2u}$ with mean 2 and second moment 5. Dominated convergence follows for $a/d<1/2$ from the exponential tail and $h\le k$. In the opposite limit $\xi\gg d$, scaling by $\xi$ instead gives moments $3\sqrt{2\pi}/4$ and 4 for $k\xi$, hence residual fraction $1-9\pi/32$. The change of optimum with height distinguishes finite spatial bandwidth from a single Fourier shell, for which the variance vanishes.

## Magnetic channel

For a single-domain inclusion take zero applied field and the body-fixed effective bias and easy axis along the initial $z$ direction and consider the angular momentum $S_y$ of a transverse internal excitation, measured in action units. Specify a body-frame spin-rotation coupling via kinetic energy $(P-S_y)^2/(2I)$, $P$ the canonical angular momentum. The $S_y^2$ term may be included in the bath. Assume no direct fluctuating external magnetic torque. Then $I\dot\theta=P-S_y$ and $\dot P=-I\omega_0^2\theta+B_e$. The effective magnetic torque is $-\dot S_y$. Equivalently use the matrix element of $-PS_y/I$ directly, so no sample-path differentiation is required. This gives
$$
 S_m(\omega)=\omega^2 S_{S_y}(\omega),\qquad
 \Gamma_\uparrow={S_e(-\omega_0)+S_m(-\omega_0)\over 2I\hbar\omega_0}.
$$
If the measured variable is volume-averaged magnetization, $S_y=\mathcal V M_y/\gamma$ with signed gyromagnetic ratio $\gamma$ and magnetic volume $\mathcal V$.

For specificity choose the linear transverse response to a conjugate drive $-f S_y$ to be $\chi_s\omega_s^2/(\omega_s^2-\omega^2-i\lambda\omega)$, $\lambda>0$. This is the damped transverse oscillator model with static compliance $\chi_s$, internal resonance $\omega_s$ set by bias and anisotropy. In equilibrium, the commutator response gives $S(+\omega)-S(-\omega)=2\hbar\,\mathrm{Im}\,\chi(\omega)$ and detailed balance gives their ratio $e^{\hbar\omega/k_BT_m}$. Therefore for $\omega>0$
$$
 S_m(-\omega)={2\hbar\chi_s\omega_s^2\lambda\omega^3\over
 [(\omega_s^2-\omega^2)^2+\lambda^2\omega^2][e^{\hbar\omega/k_BT_m}-1]}.
$$
Below resonance in the classical regime this is $2k_BT_m\chi_s\lambda\omega^2/\omega_s^2$. Its low-frequency suppression contrasts with the white plateau of (1). For two approximately pinned nearby angles separated by $\Delta\theta$, classical Gaussian torque gives a contrast exponent $(\Delta\theta)^2\int S_B(\omega)4\sin^2(\omega t/2)/\omega^2\,d\omega/(4\pi\hbar^2)$ by averaging the accumulated phase. The magnetic derivative term then stays bounded by $2(\Delta\theta)^2\langle S_y^2\rangle/\hbar^2$ even when there is nonzero librational heating. The electric term grows at asymptotic rate $(\Delta\theta)^2 S_e(0)/(2\hbar^2)$. This last comparison concerns classical, linearized, fixed-angle histories with finite endpoint variance.

The surface master-equation and spin-noise literature cited in the accompanying README motivates the coupling mechanisms. The model-specific result here is an all-size interference minimum, its two residual fractions, and its separation from a specified spin-transfer background. Correlated magnetic and electric sources would require an additional cross spectrum.

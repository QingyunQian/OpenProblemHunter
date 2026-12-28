# Cone damping of the displacement-dominated mode from regular and stationary Andreev patches

The regular width power has a direct helimagnon precedent. Substitution k_z = cQ², |k_perp| = Q into k_z²/|k| gives c²Q³/√(1+c²Q²). At fixed nonaxial direction k_z of order Q this expression would instead be order Q. In the present model a vertex of order Q and a regular velocity-matching surface at frequency of order Q would give absorption of order Q² by (2), allowing a nonvanishing width ratio. The eigenvectors and on-shell vertices of the coupled problem must be checked to decide that regime.

[Belitz, Kirkpatrick and Rosch, cond-mat/0510444](https://arxiv.org/pdf/cond-mat/0510444) derive the k_z²/|k| damping of an itinerant helimagnon and note possible directional overdamping for generic bands. See the review’s references to Eqs. (18a), (19a), (80c) and note 34. The powers alone are not claimed as new. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9633#issuecomment-8111675542).

The question in [PC-3584](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3584) involves several different limits. Here is a result for the **collisionless, intraband one-loop** limit. There is a band-geometry distinction even for that limit. In a smectic cone the displacement self-energy has absorptive part of order $Q^5$ on regular patches with a nonvanishing reduced vertex. On some other smooth, gapless, axially symmetric bands a patch alone gives at least order $Q^3$. Here $Q=|q_\perp|$. The latter estimate makes a perturbative sharp bare phonon inconsistent there. Neither estimate computes the full hydrodynamic linewidth.

## Fields and assumptions

Use a layer coordinate $\phi=z-u$, a velocity potential $\theta$ (the pair phase divided by pair mass), and
$$
n=\nabla\phi/|\nabla\phi|,\quad
e=(1-|\nabla\phi|^2)/2,\quad
v_s=\nabla\theta,\quad
X=\partial_t\theta+|v_s|^2/2,\quad
Y=\partial_t\phi+v_s\cdot\nabla\phi.
$$
Thus $e=u_z-|\nabla u|^2/2$. A smooth rotation of unstrained layers costs no compression energy. For instance use a real-time Lagrangian with terms
$$
-P_1 X+\chi X^2/2+\rho Y^2/2+\gamma Xe
-B e^2/2-K(\nabla\cdot n)^2/2 .
$$
Choose positive coefficients with $P_1>\rho>0$, $\chi,B,K>0$ and stable mixing. This keeps the nonlinear strain, both superfluid stiffnesses and the slip between layer and fluid velocities. Constants can already include static fermion corrections. Dislocations are excluded. On a patch use a scalar quasiparticle field with kinetic term $i\partial_t$ and Weyl-ordered Hamiltonian symbol
$$
p\cdot v_s+ E(k,s,e,X)+h(k,s)Y,\qquad
k=p\cdot n,\quad s=|p|^2-k^2 .
$$
This is a comoving quasiparticle convention. The Doppler term supplies advection, and $X,Y$ are material scalars under boosts. The symbol is a local band expansion, away from band crossings. Take $E$ even and $h$ odd in $k$ for equivalent layer orientations, or pair the reversed patches. No assertion is needed that these are all possible terms. Smooth curvature vertices of order $Q^2$ in the cone may also be added below. This construction uses the symmetry framework of [Radzihovsky](https://arxiv.org/abs/1102.4903), especially the distinction between smectic and phase stiffness.

Write $\xi(p)=E(p_z,|p_\perp|^2,0,0)$ measured from the chemical potential,
$$
a=2E_s,\quad v_z=E_k,\quad d=v_z-a p_z,\quad b=E_e .
$$
An in-plane tilt gives $\delta k=-p_\perp\cdot\nabla_\perp u$, $\delta s=-2p_z\delta k$. In the Fourier convention $\exp(iq\cdot x-i\omega t)$ the bare $u$ vertex, with $i$ removed, is
$$
V=-d\,p_\perp\cdot q_\perp+bq_z+h\omega.
\tag{1}
$$
The momentum in (1) is the **midpoint** of the two fermion legs. This is important even to the leading coefficient. The harmonic $u,\theta$ mixing is $O(\omega q_z)$ and the inverse phase propagator is of order $Q^2$ in the sector considered below. Hence the phase component per unit displacement is $O(Q^2)$ and its derivative vertex changes (1) by at most $O(Q^3)$. We use the unbroadened mixed harmonic modes in this one-loop calculation.

## Cut theorem

Take $q=(Q,0,c Q^2)$, $c$ in a compact interval and $\omega=wQ^2+o(Q^2)$ with $w>0$. The bare value is $w=\sqrt{(K+Bc^2)/\rho}$. Work first on a smooth compact patch with nonnegative weight $A$, smooth band and $|a|\ge a_0>0$. The weight counts the patch once in the momentum integral. With $\xi_\pm=\xi(p\pm q/2)$, the positive absorption at fixed $T>0$ is
$$
D=\pi\int\frac{d^3p}{(2\pi)^3} A(p)|V|^2
 [f_T(\xi_-)-f_T(\xi_+)]\delta(\omega-\xi_++\xi_-).
\tag{2}
$$
This follows by taking the imaginary part of the retarded intraband bubble, or by subtracting the two Pauli-blocked transition probabilities. Purely static seagulls give no such cut. Then
$$
\lim_{Q\downarrow0}\frac{D}{Q^5}
=\frac{\pi w}{(2\pi)^3}
\int_{p_x=0}\frac{A(-f_T'(\xi))}{|a|}
\left| -\frac d a(w-cv_z)+bc+hw\right|^2\,dp_y\,dp_z .
\tag{3}
$$
For a smooth added vertex $Q^2 L(p,c,w)+o(Q^2)$ in the same convention add $L$ inside the modulus. The limit is positive exactly when the reduced vertex is nonzero on a set of positive weighted area.

Indeed the centered difference is $a p_x Q+v_z c Q^2+O(Q^3)$ also in first derivatives. Every resonant root in the patch has $p_x=O(Q)$. At such a root
$$
p_x Q=(w-cv_z)Q^2/a+o(Q^2).
$$
After dividing the delta argument by $Q$ the root tends to the regular plane $p_x=0$ with normal derivative of magnitude $|a|$. Local implicit coordinate charts and a partition of unity therefore give the delta factor $1/(Q|a|)$ to leading order. The Fermi difference on the shell divided by $\omega$ tends uniformly to $-f_T'$. Substituting proves (3), including patches with zero leading coefficient. Thus the pole half-width contribution $D/(2\rho\omega)$ is generically of order $Q^3$, with ratio to frequency of order $Q$. Here and below the pole formula is perturbative about a propagator with finite positive inertial coefficient.

One useful robustness bound follows without taking the limit in (3). Let $\mathcal L=1+|\log Q|$. If the cone variable, $w,w^{-1}$, vertex coefficients, inverse radial slope, the requisite band derivative bounds, inverse inertia and total weighted transverse chart area are all bounded by fixed powers of $\mathcal L$, the same regular-root estimate gives $D/(2\rho\omega^2)=O(Q\mathcal L^M)$ for some fixed $M$. In this version assume uniformly smooth charts with at most polylogarithmically many sheets and the stated dispersion and vertex bounds including the remainders. Indeed the root lies within $Q$ times a polylogarithm of the plane, and the correction to its scaled normal derivative is smaller than the inverse-slope lower bound. This allows logarithmically running elastic coefficients in this channel. It does not bound damping generated by the elastic nonlinearities.

## A regular Fermi surface can violate the radial hypothesis

On a local patch choose
$$
E(k,s,0,0)=(s-s_0)^2+k^2-k_0^2,\qquad s_0,k_0>0.
$$
Work near $s=s_0$, $p_z=k_0$, $p_x>\sqrt{s_0}/2$ with positive patch weight. The band crosses zero transversely in $p_z$, but $a=4(s-s_0)$ vanishes on the cylinder. The zero set of the scaled energy difference at $Q=0$ is now $s=s_0$ in this patch. Its gradient is nonzero since $\nabla(a p_x)=8p_x(p_x,p_y,0)$ there. On the perturbed root $V/Q\to-2p_zp_x$, independent of all smooth $b,h$. Coarea as before gives
$$
\lim D_{\rm patch}/Q^3
=\frac{\pi w}{(2\pi)^3}
\int_{s=s_0}\frac{A(-f_T')\,4p_z^2 p_x^2}{|\nabla(a p_x)|}\,dS>0 .
$$
All other disjoint patches add nonnegatively in (2). No estimate at the intersection of the two zero sheets is required. The absorptive correction exceeds the order-$Q^4$ restoring term on the assumed pole. Extrapolating the small-width formula to infer a new dispersion would be unjustified. This is a symmetry-allowed local band example, not a microscopic calculation of the bands for a particular gas. At fixed $T$ even a thermally suppressed patch can matter in the asymptotic power count.

The direction also matters. For $q_\perp=0$, $q_z>0$, test a displacement wave with $\omega/q_z\to v>0$. A regular $v_z=v$ sheet and a nonzero order-$q_z$ vertex give $D\asymp q_z^2$ by (2). Axial sound mixing must now be included in the eigenvector and vertex. There is no generic small ratio from the cone argument in that direction.

## Decay of a fermion on a regular patch

For the bare phonon contribution fix an external momentum $P$ with $\xi(P)=0$, $P_\perp\ne0$ and $|a(P)|>0$. Integrate over $Q<|q_\perp|=r<2Q$, $q_z=c r^2$ in a bounded interval of $c$. Denote the azimuth relative to $P_\perp$ by $\alpha$. Up to a positive convention-dependent constant the emission term in the retarded decay rate is
$$
\int r^3dr\,dc\,d\alpha\
\frac{|V(P-q/2,q)|^2}{2\rho\omega_q}
[1+n_B(\omega_q)-f_T(\xi(P-q))]
\delta(\xi(P)-\xi(P-q)-\omega_q).
$$
Absorption uses the reversed process with factor $n_B+f_T$ at the final energy. The scaled delta argument has two simple azimuthal roots tending to $\cos\alpha=0$ with absolute derivative $|a(P)P_\perp|$, hence a factor $1/r$ from the unscaled delta. The midpoint identity used for (3) gives $|V|=O(r^2)$ and the same leading reduced vertex evaluated at $P$. At fixed positive $T$ and $Q^2\ll T$ the thermal weight is asymptotic to $T/\omega_q$. Thus the shell contributes
$$
O\left(T\int_Q^{2Q} r^2dr\right)=O(T Q^3),
$$
with a matching positive lower bound if the reduced vertex is nonzero on an interval of $c$. At $T=0$ take an on-shell path $P(E)\to P$ with energy $E>0$. Only emission with $\omega_q<E$ survives. The shell power before this cutoff is $Q^5$, giving $O(E^{5/2})$ from the cone with a matching lower bound under the same nondegeneracy. This zero-temperature check uses a different order of limits.

The thermal cone integral converges in the infrared. Its nonzero value on any fixed sufficiently small allowed shell survives as the external energy tends to zero by continuity. Thus even the regular-patch one-loop fermion has a thermal width at zero energy under the positivity condition. The shell exponent is **not** the exponent of a vanishing full thermal rate as a function of external energy.

## Remaining problem

Sharp internal lines approximate a collisionless frequency window. The last observation itself warns against treating this as an asymptotically exact window at fixed temperature. The calculations do not include collision integrals, vertex resummation, nonlinear phonon decay, or the full distribution of radial stationary patches of a microscopic LO band. The [pair-density-wave review](https://arxiv.org/abs/1904.09687) and [Gaussian FFLO study](https://arxiv.org/abs/2405.14218) give further context. A decision on the true fixed-temperature coupled infrared poles requires additional work.

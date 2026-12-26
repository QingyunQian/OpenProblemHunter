# Which coherence length sets the mirror specification?

Consider the dissipative *image* channel alone. I take a thick local half-space with a flat electrical surface, and a weak periodic phase modulation treated as part of the ideal electron optics. The apertures, etch depth, layer stack, transverse wavefunction and donor scattering time are not specified uniquely. I give both a two-ray transfer function and one explicit beam observable. These are model predictions at 300 K, not a universal DC specification for a wafer.

## Electromagnetic reduction

Take two normal paths with lateral displacement $d$, turning together. Use SI, positive frequencies with field convention $\exp(-i\omega t)$, and two-sided symmetrized noise. Put $b=eE/(2m_e)$, $E=10^7$ V/m, $z_0=500$ nm and $bT^2=200$ micrometres. Up to the field edge use $z(t)=z_0+bt^2$ for $|t|\le T$, continued by its tangents on both sides. The two incoming and outgoing branches thus have the nominal 2 keV in the nonrelativistic approximation.

For planar in-plane wave number $K>\omega/c$ introduce $q=\sqrt{K^2-\omega^2/c^2}$ and
$$
 r_p=\frac{\epsilon q-\sqrt{K^2-\epsilon\omega^2/c^2}}
 {\epsilon q+\sqrt{K^2-\epsilon\omega^2/c^2}},\qquad
 \epsilon=\epsilon_b+\frac{i}{\epsilon_0\rho\omega(1-i\omega\tau)} .
$$
Choose positive real part for the root. With Fourier measure $d^2K/(2\pi)^2$ the reflected Maxwell Green function has $zz$ component $K^2 c^2 r_p e^{-q(z+z')}/(2q\omega^2)$. Indeed the outgoing scalar propagator is $i/(2k_z)$ with $k_z=iq$, each TM polarization contributes $Kc/\omega$ in the normal direction, and TE has zero projection. Evanescent noise vanishes for the lossless perfect conductor. Propagating radiation, including acceleration radiation, is outside this image-channel comparison.

The symmetrized electric spectral density is $\hbar\mu_0\omega^2\coth(\hbar\omega/(2k_BT_b))\operatorname{Im}G$ at bath temperature $T_b$. In temporal gauge divide by $\omega^2$ for the vector potential and couple to the current $-e\dot z$. For a Gaussian bath the modulus is the exponential of minus half the phase-difference variance. Equal self phases cancel and there is no odd lateral phase by reflection. The two-path factor after azimuthal averaging is $2(1-J_0(Kd))$. Integrating by parts gives $\int\dot z e^{-qz+i\omega t}dt=i\omega I/q$ with $I=\int e^{-qz+i\omega t}dt$. Boundary terms vanish for each positive $q$. With $K\,dK=q\,dq$ the ratio multiplying the ideal density matrix is $\exp[-W(d)]$, where
$$
 W=\frac{e^2}{4\pi\epsilon_0\hbar}\int_0^\infty dq\int_0^\infty\frac{d\omega}{\pi}
 (1-J_0(Kd))\frac{K^2}{q^2}|I|^2
 \coth\frac{\hbar\omega}{2k_BT_b}\operatorname{Im} r_p .
$$
This retains interference of the approach and return. In particular, adding two positive constant-velocity rates would omit a cross term.

Write $x=\sqrt{qz_0}$, $r=\omega/\sqrt{qb}$, $h=T\sqrt{qb}=20x$. Completing the square for the removed Gaussian tails and integrating the tangent continuations gives, with the Faddeeva function $w$,
$$
 I=\frac{e^{-x^2}}{\sqrt{qb}}\left[\sqrt{\pi}e^{-r^2/4}
 +2\operatorname{Re}e^{-h^2+ihr}\left(\frac1{2h-ir}
 -\frac{\sqrt\pi}2w(r/2+ih)\right)\right].
$$
In the second term the real part acts on the entire product. The far extension matters for a well-posed light-line limit. At fixed $\omega>0$, $I=O(q)$ as $q\to0$ by the two opposite tails and their connecting segment. In the electrostatic white-noise check, take $K=q$, $\operatorname{Im}r_p=2\epsilon_0\rho\omega$, classical coth and an unbounded parabola. The result is
$$
 W_{\rm white}=\frac{e^2 k_BT_b\rho}{\pi\hbar^2}\sqrt{\frac{\pi}{2b}}
 \int_0^\infty\frac{dq}{\sqrt q}\,e^{-2qz_0}(1-J_0(qd)).
$$
It vanishes quadratically in separation. A good DC conductor can still have an appreciable electrodynamic correction because the wave number *inside* the metal need not be close to $q$.

## Design numbers

I prescribe $(\epsilon_b,\tau,\rho)=(1,25\,{\rm fs},2.4\,10^{-8}\,\Omega\,{\rm m})$ for a gold-like coating thick compared with the active penetration depths. For doped silicon I prescribe $(11.7,50\,{\rm fs})$ and vary $\rho$ in $\Omega\,{\rm m}$ at fixed scattering time. These are response inputs, without a conversion to nominal dopant concentration. Loss $1-e^{-W}$ as a fraction is

| $d$ (micrometres) | metal | silicon $10^{-5}$ | silicon $10^{-3}$ | silicon 1% crossing in ohm m |
|---:|---:|---:|---:|---:|
|0.10|0.000000951|0.000135|0.01331|0.000746|
|0.25|0.00000584|0.000820|0.07820|0.000123|
|0.50|0.0000221|0.00299|0.2573|0.0000336|
|20|0.00138|0.05845|0.9951|0.000000934|

The integral covers all intermediate separations, and the program also lists 1, 2, 5 and 10 micrometres. The 20 micrometre metal loss in a purely electrostatic treatment would be 0.000128. For silicon at $10^{-3}$ the corresponding two losses at 500 nm are 0.257294 (electrostatic) and 0.257300 (electrodynamic).

For a uniform coherent array of $N$ equal pointlike periods of pitch $p$ filling 20 micrometres, the ratio of the principal diffraction maximum to its dissipation-free value is
$$
 1-\frac{2}{N^2}\sum_{j=1}^{N-1}(N-j)(1-e^{-W(jp)}).
$$
This follows by counting ordered pairs, retaining the diagonal. Equivalently the normalized intensity Fourier component at lag $j$ suffers just $e^{-W(jp)}$.

The peak drops 1% at $\rho\simeq2.401\,10^{-6}$ for 500 nm pitch and $2.400\,10^{-6}$ for 100 nm pitch. In this example the metal costs about 0.060% in either case. An interferometric visibility with specified reference rays and an aperture-integrated peak are different measurements.

## Checks and limits

The numerical thresholds use bracketed roots. Double quadrature uses piecewise Gauss–Legendre in $x,r$ with nodes resolving the field edge, the low-frequency region and oscillatory Bessel factor. Compare orders 8 and 14 with upper cutoffs extended from (4.5,128) to (5.5,512), and 6 versus 9 for the more expensive beam sum. Rounding to three figures is conservative relative to the observed changes. All nonzero tabulated lags increase on a 32-point log resistivity scan from $10^{-7}$ to 0.02. These are numerical crossings on the conducting branch, without an assertion of global monotonicity over arbitrary dielectric functions.

The flat-surface approximation is most natural for shallow grooves (a static Fourier modulation decays as $\exp(-2\pi z_0/p)$), and local thermal equilibrium, small recoil and fixed eikonal rays are assumed. The static attenuation of a grating harmonic alone does not bound a change in the homogenized surface impedance. A thin coating, spatial dispersion, a depletion layer or changed beam envelope requires new input. No error bar on those material and geometry choices follows from quadrature convergence.

The [design](https://doi.org/10.1103/PhysRevA.98.063806) supplies the scales. See [free-electron theory](https://arxiv.org/abs/2602.14693) for Green-tensor decoherence and [parallel-beam tests](https://arxiv.org/abs/2001.06154) for a different geometry.

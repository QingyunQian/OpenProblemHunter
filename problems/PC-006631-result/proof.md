# Rotational recoil of a wavelength-scale dielectric dumbbell in a standing wave

Quantum torque and decoherence in the weak-contrast, slow-rotation regime, retaining all spatial phase orders of a finite nonspherical body.

For two linked dielectric lobes half a wavelength apart, I obtain a nonzero optical angular stiffness at first order in susceptibility and give the leading rotational variance growth and a right-angle coherence decay rate at second order by convergent solid-angle quadratures.

## Slow rotor scattering

Let a real scalar relative susceptibility $`\chi`$ fill two spheres of radius $`b`$ with centers $`\pm l u`$, joined by a rigid optically matched link. Unit vector $`u`$ is a body axis. The incident electric phasor is $`E_0\hat x\cos kz`$. Fix the center at an antinode by an independent stiff trap. Write $`V=8\pi b^3/3`$ and $`f(t)=3(\sin t-t\cos t)/t^3`$, with $`f(0)=1`$. Integrating the induced-dipole energy yields, to order $`\chi`$,

```math
U=-U_0[1+f(2kb)\cos(2kl u_z)]/2,\qquad U_0=\epsilon_0\chi V|E_0|^2/4.
```

For rotation $`u=(0,\cos\theta,\sin\theta)`$ the torque is $`-U_0 f(2kb)kl\cos\theta\sin(2kl\sin\theta)`$. The equilibrium stiffness at zero is $`2U_0 f(2kb)(kl)^2`$. A weak independent azimuthal trap can select the equilibrium in the transverse plane.

In the orientation representation use the rigid kinetic energy plus $`U`$ and integrate Lindblad dissipators over outgoing directions $`n`$ and real transverse polarizations $`e`$. The multiplication jump is

```math
L_{ne}=\sqrt{R_0}(e\cdot\hat x)A(n,u),\quad
R_0=\frac{c\epsilon_0|E_0|^2}{2\hbar\omega}\left(\frac{k^2\chi V}{4\pi}\right)^2,
```


```math
A=\tfrac12\sum_{\pm} f(kb|n\pm\hat z|)\cos[kl(n\pm\hat z)\cdot u].
```

Indeed the retarded far electric amplitude follows by Fourier transforming the polarization $`\epsilon_0\chi E_{\rm inc}`$ over the two balls and projecting transverse to $`n`$. Divide its intensity times distance squared by photon energy. The scattered outgoing coherent amplitudes in a short interval are $`L\sqrt{dt}`$. Tracing their overlap gives the jump dissipator with the no-photon term fixed by normalization. The standing-wave symmetry makes the amplitudes real up to a common phase, so there is no dissipative angular drift here. Size is unrestricted in this Born coefficient. In a spherical expansion each cosine keeps all even partial waves and the transverse projector supplies the vector radiation pattern. This resums multipoles lost by truncating to the net dipole.

## Recoil and limits

Write $`d\mu=(1-n_x^2)d\Omega`$. Coherences between $`u,u'`$ decay at rate

```math
R_0\int(A_u-A_{u'})^2 d\mu/2.
```

For the generator $`J_x`$ the local dissipative variance rate at alignment is $`\hbar^2 R_0\int(\partial_\theta A)^2d\mu`$, by applying the double commutator to $`J_x^2`$. At zero tilt differentiate each cosine to $`-kl(n_z\pm1)\sin(kl n_y)`$. Specify $`kl=\pi/2`$, $`kb=0.4`$. At $`u'=\hat z`$ the two signed cosine terms have opposite signs near generic outgoing directions, while at $`\hat y`$ they add. Both integrals are strictly positive by continuity from open sets. The supplied deterministic quadrature reports dimensionless stiffness, variance rate and decoherence rate with a resolution check. Multiplication by $`U_0,\hbar^2 R_0,R_0`$ respectively gives physical units.

As $`kl,kb\to0`$, $`U\to-U_0`$ and $`A\to1`$, giving total rate $`8\pi R_0/3`$ and zero orientational decoherence, as required for a scalar first-order polarizability. More generally replacing $`\chi V\hat x`$ inside the radiation integral by the uniform-field integrated polarization divided by $`\epsilon_0 E_0`$ gives the usual rotating quasistatic polarizability tensor contraction in the dipole limit. Shape anisotropy from internal-field corrections enters this scalar material at higher contrast order. The finite-size terms above already survive in its leading coefficients.

## Context and sources

The rotor review and Lorenz–Mie sphere work motivate going beyond dipole recoil. I use weak scattering to keep the full shape transform analytically and evaluate a rotational example with two distinct finite-size factors. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6631) · [arXiv 2102.00992](https://arxiv.org/abs/2102.00992) · [arXiv 2212.04838](https://arxiv.org/abs/2212.04838)

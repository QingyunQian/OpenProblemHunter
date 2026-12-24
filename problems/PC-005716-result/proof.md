# Liquid-core chiral sum-frequency generation with discrete pump phase resets

Design for a homogeneous model chiral liquid with specified dispersion, a circular conducting guide and mode-selective coherent pump injection.

Two TM pumps have a strictly signed radial overlap with a TE sum-frequency port. Twenty phase-reset sections give over 11 times the source amplitude per coherence length, whereas a guide with no resets cancels exactly in the lossless limit.

## Guide and medium

Use radius $`a=3c/\omega`$ and a perfect electric wall between feed planes. Take an isotropic nonmagnetic transparent liquid model with relative permittivity $`1+24/(25-x^2)`$ at $`x=\Omega/\omega=1,2,3`$ (lossless retarded Lorentz oscillator limit). Its sum-frequency polarization phasor is $`\sigma\epsilon_0\chi E_1\times E_2`$, $`\chi=10^{-13}`$ m/V in the ordered phasor convention, $`\sigma=\pm1`$. Opposite frequency ordering has the opposite coefficient before taking the cross product. Such a nondegenerate response can for instance be implemented in a narrowband constitutive model by a cross product of one real field and a differently filtered field, choosing the difference of filter gains at the pumps to fix the stated coefficient. Neglect spatial dispersion and pump depletion.

Use $`\exp(i\beta z-i\Omega t)`$. Let $`u,v`$ be the first positive zeros of $`J_0,J_1`$, $`r`$ the radius in units of $`a`$, and $`b_j=\beta_j a=\sqrt{9j^2\epsilon_j-w_j^2}`$ with $`(w_1,w_2,w_3)=(u,u,v)`$. For unit axial pump phasors, the TM fields are

```math
F_j=J_0(ur)\hat z-i(b_j/u)J_1(ur)\hat r.
```

These solve divergence and the conducting boundary condition. Detect the azimuthal TE field $`J_1(vr)\hat\phi`$. Within the open core the first pump traces an ellipse and the second has a different aspect ratio in the same plane.

## Three-dimensional drive and detection

The two TM fields alone are planar. Add a synchronous, nonzero, phase-locked TE component at the second frequency by launching TE01 together with TM01. Its longitudinal phase can run freely inside each section. It has no projection onto the signal through its cross product with the first pump, which lies in the meridional plane. At an interior point the fundamental ellipse spans that plane and is noncircular except at isolated radii. The second harmonic has a normal component and a nonzero in-plane component. Any orthogonal map combined with a time shift preserving the fundamental must act by $`+I`$ or $`-I`$ in its plane, with shift zero or half-period. The second harmonic excludes the latter, and fixes the normal in the former. Hence no improper symmetry survives.

By electric reciprocity the detected source is proportional to

```math
-i\sigma\chi\frac{b_2-b_1}{u}\int_0^1 r J_0(ur)J_1(ur)J_1(vr)\,dr.
```

All factors under the integral are positive inside. Multiplicative constants are the pump amplitudes, $`2\pi a^2\epsilon_0`$ and the usual port conversion $`i3\omega/(4P_3)`$ with $`P_3`$ the time-averaged power of the detection profile. Thus exchange of enantiomer reverses the field. A phase-locked local oscillator at the output resolves the sign.

## Accumulation

Here $`b_3-b_2-b_1\simeq1.762`$, so $`\ell=\pi a/(b_3-b_2-b_1)\simeq1.783a`$. At each multiple of $`\ell`$ an ideal directional side port adds minus twice the incoming first-frequency amplitude in its forward mode, with the backward port matched and the other frequencies transparent. Equivalently specify an ideal frequency-selective phase inverter. This is a driven boundary condition on modes, keeping the susceptibility homogeneous. With constant pumps apart from these signs, sum the signal over $`L=20\ell`$. Each signed interval integrates to $`-2i\ell/\pi`$ in the output rotating frame. The total magnitude is $`40\ell/\pi`$ in units of the source per length. Without the signs it vanishes.

For a quantitative budget allow each of the three amplitude attenuation coefficients up to $`0.001/a`$. Their combined propagation factor deviates from one by at most $`2(0.001)L/a`$ (two pumps up to $`z`$, one signal thereafter). Allow also complex source and phase errors of at most 0.01 relative to the intended signed source at every point, after factoring propagation loss. The triangle inequality leaves at least $`(2/\pi-0.002L/a-0.01)L>11\ell`$. The extra TE pump can have small attenuation within this length provided it stays nonzero. These bounds specify the engineering requirements independently of the absolute conversion efficiency.

## Context and sources

The synthetic chiral photonics paper motivates the guide approach. The construction below uses a dispersive constitutive example, a sign-definite overlap integral and an explicit tolerance budget. I found no prior Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5716) · [arXiv 2610.05271](https://arxiv.org/abs/2610.05271)

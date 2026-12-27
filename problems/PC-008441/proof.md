# Seventh-harmonic discrimination across a rigid translation of two nodal rings

I test a **calibrated pair** of bulk band structures. The field is along the line of centers. The distinguishable quantity is the seventh harmonic relative to the fundamental, at a specified excursion. I also give a reason not to interpret this observable as a quantized label.

## Exactly the same shapes

Use lattice units on the periodic cube, and let
$$
 f=2.5-\cos x-\cos y-\cos z+i\sin z,\quad
 g=2.5-\cos(x-s)-\cos y-\cos z+i\sin y,\quad u=fg,
$$
$$
 H=0.07\cos x\cos y\,1+
 0.72(1+0.12\cos x+m\cos(y+z))
 \frac{\Re u\,\sigma_x+\Im u\,\sigma_z}{\sqrt{1.3^2+|u|^2}} .
$$
Energies are eV and $m=0.12$. This is a real two-orbital crystal with exponentially decaying hoppings (analytic in a strip), finite bandwidth, anisotropic velocities, a dispersive crossing energy and both electron and hole occupations. No continuum momentum cutoff or nodal linearization is used. It is a lattice benchmark, without a fit to a particular compound.

The prefactor stays positive. The first loop bounds $\cos x+\cos y\ge1.5$ in $z=0$ and the second bounds $\cos(x-s)+\cos z\ge1.5$ in $y=0$. At the other possible sine zeros, $\pi$, the real equation has no solution. Each simple zero has a real two-band sign holonomy on meridians (the argument winds once). The second curve pierces the first disk at candidate abscissas $s\pm\pi/3$ modulo $2\pi$. For $0<s<2\pi/3$ exactly one is interior. For $2\pi/3<s\le\pi$ neither is, and the curves are separated by disjoint horizontal-coordinate ranges on the circle. Thus $s=3\pi/6$ and $5\pi/6$ compare a link with an unlink. Neither loop is bent or rotated in the comparison.

## Interband and relaxation dynamics

Write time in optical radians and advance $x$ by $A\sin t$. I use $\hbar\omega=0.32$ eV, $A=1$, chemical potential 0.035 eV and thermal energy 0.060 eV (a hot electronic distribution). For each canonical momentum evolve the one-body occupation
$$
 \dot R=-i[H(t),R]/(0.32\,{\rm eV})+\gamma(F(H(t))-R),
 \qquad F(E)=(1+\exp((E-0.035)/0.060))^{-1},
$$
with $\gamma=1.15$. This is a relaxation-time reservoir, with injection and loss, no conservation constraint on the instantaneous carrier number. It preserves $0\le R\le1$ by variation of constants. The instantaneous eigenbasis rotates. The off-diagonal density and the off-diagonal current vertex are retained throughout. The orbital basis avoids differentiating singular eigenvector gauges. The measured current in common units is the zone average of $-\operatorname{tr}R\,\partial_x H$. If the field observable is a current derivative, its seventh/fundamental **intensity** ratio has a further common factor 49.

Freeze coefficients at each step midpoint. The exact frozen update is a Fermi reset with weight $1-e^{-\gamma\Delta t}$ plus a unitarily rotated old state with weight $e^{-\gamma\Delta t}$. In Bloch coordinates the angle is $2D\Delta t/0.32$ with $D$ half the band splitting. In the current vertex the derivative along the splitting uses $d(r/\sqrt{1.3^2+r^2})/dr=1.3^2/(1.3^2+r^2)^{3/2}$ for $r=|u|$. The perpendicular derivative retains the rotation of $u$. For current quadrature average the states before and after the step at the midpoint vertex. Each period contracts initial differences exactly by $\exp(-2\pi\gamma)$. Starting empty and retaining period four thus suppresses transients. No grid node is on the sine-zero planes for the even shifted grids used.

## Discrimination and controls

The modulus of a Fourier coefficient is normalized by the number of time steps. Results from [the calculation](trace/check.txt) are

| grid per axis / steps | linked 5 | unlinked 5 | linked 7 | unlinked 7 |
|---|---:|---:|---:|---:|
|24 / 72|2.320e-5|9.970e-6|4.409e-6|5.994e-7|
|36 / 108|2.346e-5|9.062e-6|4.398e-6|5.497e-7|
|48 / 144|2.352e-5|9.122e-6|4.405e-6|5.649e-7|

The last fundamental amplitudes are 0.005835 and 0.006447. The normalized seventh amplitudes are approximately **0.000755 and 0.0000876**. A cut at 0.0003 separates the two calibrated structures by a margin well outside the observed resolution drift. At the last grid the maximum difference between the Fourier moduli in periods three and four is below $3\,10^{-10}$. These are numerical convergence checks rather than rigorous continuum error intervals.

* At $A=0.5$ the two seventh amplitudes nearly agree. Extrapolating the linked amplitude perturbatively by $2^7$ gives about $9.8\,10^{-6}$ at unit excursion, over twice the computed amplitude. At $A=1.45$ the linked seventh remains larger but the fifth ordering reverses. This tests finite-field response rather than one susceptibility.
* Reducing $\gamma$ to 0.85 gives seventh amplitudes $8.59\,10^{-6}$ and $1.31\,10^{-6}$. Removing the mixed velocity modulation ($m=0$) gives $3.52\,10^{-6}$ and $8.99\,10^{-7}$. These sensitivity checks use grid 32 and 128 steps. The relative separation survives.
* Translation from $s/\!(\pi/6)=3.8$ through 4 to 4.2 gives seventh amplitudes 2.62, 2.20 and 1.80 in units of $10^{-6}$. The response changes **smoothly** at touching. In fact $H$, its current vertex and the matrix Fermi function are analytic through the degeneracy, and the period map is a strict contraction with a uniformly invertible fixed-point equation. Zone integration therefore retains continuity.

This last fact rules out a uniform positive margin as the linked and unlinked members approach contact. The effect is a finite-distance signature in the fixed-shape protocol of the question. Relative displacement also changes the velocities via the other factor of $fg$. The data cannot isolate a contribution invariant under arbitrary band changes or identify an unknown material without calibration.

For the ballistic comparison see [Tai and Lee](https://arxiv.org/abs/2006.16851) and [the original nodal enhancement proposal](https://doi.org/10.1103/PhysRevB.102.035138).

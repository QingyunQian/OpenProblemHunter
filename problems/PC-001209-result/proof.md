# Three-axis optical trapping at an exact coated-sphere dipole zero

Constructive full-wave example for a passive lossless scattering-cancellation shell and a full-solid-angle dipole beam in vacuum.

With 100 mW at one micrometre the transverse and axial restoring stiffnesses are about $`2.431\,10^{-7}`$ and $`1.596\,10^{-7}`$ N/m. Plane-wave scattering falls by over 3700 relative to the bare core. At the centered trap the incident channel has exactly zero scattering. Displacement couples it to uncancelled channels.

## Design

Let $`k=2\pi/\lambda`$, $`\lambda=1`$ micrometre. The spherical core has size parameter $`x=0.35`$ and index $`N=1.5`$. The outer radius has size parameter $`X=0.5`$. Both permeabilities are one. Choose a shell index $`y`$ at an electric dipole zero in

```math
0.79600295078\le y\le0.79600295079 .
```

The certificate below proves existence. A subunity positive permittivity at the design frequency is possible for instance in an ideal lossless plasma model with $`\omega_p/\omega=\sqrt{1-y^2}`$. No broadband constant subunity index is required.

Use the regular electric $`l=1,m=0`$ wave. Its normalized tangential plane-wave amplitude on the entire sphere of propagation directions is

```math
f(n)=\sqrt{3/(8\pi)}(e_z-n_z n).
```

This specifies amplitude, phase and polarization of the illumination, i.e. a coherent pair of opposing hemispheres. Normalize total inward power to $`P`$.

## Force from asymptotic stress

Use time factor $`e^{-i\omega t}`$ and let $`S`$ map incoming directional amplitudes to outgoing ones, identified by **propagation** direction so free transmission is the identity. Indeed stationary phase of a Herglotz integral gives outgoing and incoming coefficients proportional to $`f(n)`$ and $`-f(-n)`$ at observation direction $`n`$. The far-sphere radial Maxwell momentum flux is power divided by $`c`$ in propagation direction, with incident/outgoing cross terms cancelling between electric and magnetic stresses. For a center displaced by $`r`$, the incident amplitudes there acquire $`f_r=e^{ik n\cdot r} f`$. The force is therefore

```math
F_i=(P/c)\left(\langle f_r,n_i f_r\rangle-\langle S f_r,n_i S f_r\rangle\right).
```

The sphere acts by unit scalars $`s_{El},s_{Ml}`$ on electric and magnetic spherical waves. At the design root $`Sf=f`$, giving zero force. Differentiation at zero yields

```math
\partial_j F_i=(2kP/c)\Im\langle n_i f,S n_j f\rangle .
```

For clarity, with $`\nabla_S`$ the sphere gradient, $`n_j\nabla_S n_z`$ is half the gradient of $`n_j n_z`$ plus half $`(n_j e_z-n_z e_j)`$. These are an electric quadrupole and a magnetic dipole. The latter vanishes for $`j=z`$. Direct angular integration gives total squared norms $`1/5`$ for $`z`$ and $`2/5`$ for either transverse direction, of which $`1/4`$ is magnetic for each transverse direction. Different axes are orthogonal in each channel. Thus the restoring matrix is diagonal with

```math
\frac{\kappa_x}{2kP/c}=\frac{\kappa_y}{2kP/c}=-\Im(s_{M1}/4+3s_{E2}/20),\qquad
\frac{\kappa_z}{2kP/c}=-\Im(s_{E2})/5 .
```

This force derivative has **no multipole truncation**. Linear stability comes from phase differences even though the central wave is transparent.

## Reproducible wave matching

Write $`p_l(t)=t j_l(t)`$ and $`q_l(t)=t y_l(t)`$ for the real Riccati functions (here $`y_l`$ denotes the Neumann function). In a homogeneous region of index $`n`$ the radial solution is a combination of these evaluated at $`nkr`$. Match the pair consisting of the value and argument derivative times $`n`$ for magnetic waves or $`1/n`$ for electric waves, by continuity of tangential fields. Start with the regular solution at the core, propagate the matched shell combination to its outside surface and denote its pair by $`(u,v)`$. At argument $`X`$ define

```math
a=u p_l'-v p_l,\quad h=u q_l'-v q_l,\qquad s_l=1-2a/(a+ih).
```

Indeed the exterior solution is $`p_l-a(p_l+iq_l)/(a+ih)`$, with incident half wave unchanged. The denominator cannot vanish since the radial Wronskian is nonzero.

The program uses rational intervals, monotonicity on $`(0,1)`$ for sine and cosine with Taylor remainders, and the three-term recurrence. The imaginary part of $`s_{E1}`$ changes from negative to positive between the rational endpoints. The interval check also restricts dipole scattering to the neighborhood of $`+1`$ via the cross-section bound, excluding $`-1`$. Thus there is an exact root. Throughout the bracket the two dimensionless restoring expressions above lie in $`(0.0000579,0.0000581)`$ and $`(0.0000380,0.0000382)`$ respectively. At the root their conversion at $`P=0.1`$ W gives the stated stiffnesses.

## Plane-wave verification including the infinite tail

Normalize the scattering cross section by the same outer area in both comparisons. In these conventions

```math
Q=\frac1{2X^2}\sum_{l\ge1}(2l+1)(|s_{El}-1|^2+|s_{Ml}-1|^2).
```

The uncoated comparison sets $`y=1`$. Through degree three the script directly encloses every term. For $`l\ge4`$ the regular interior value and matched slope remain positive: each radial equation has positive coefficient in $`u''=[l(l+1)/t^2-1]u`$ on its segment and the interface factors are positive. At $`X=1/2`$ write $`\chi_l=-q_l`$. The recurrence starting at $`\chi_0=\cos X,\ \chi_1=\cos X/X+\sin X`$ gives

```math
\chi_l\ge(2l-2)\chi_{l-1}/X,\quad
q_l'\ge[l-X^2/(2l-2)]\chi_l/X
```

for $`l\ge2`$. The alternating regular series bounds $`p_l`$ by $`X^{l+1}/(2l+1)!!`$ and $`p_l'`$ by $`(l+1)X^l/(2l+1)!!`$, both positive. Hence

```math
|s_l-1|\le2\max(p_l'/q_l',p_l/\chi_l)
\le\frac{4X^{l+1}}{(2l+1)!!\,\chi_l}.
```

Use $`\chi_1\ge1/(2X)`$ and iterate the lower bound. The resulting majorant for successive degrees in $`Q`$ has ratio below $`1/2`$ directly from the factors. Twice its degree-four value is below $`8.55\times10^{-12}`$. Thus the coated value is below $`4.5\times10^{-7}`$ and the bare value above $`0.0017`$. This is a multipole cloak with a nonzero scattering operator away from the cancelled channel.

## Context and sources

The optical tweezers roadmap motivates GLMT at a cloak wavelength. I use standard spherical wave matching and momentum flux to give a specific cloak and shaped input, with rational interval checks on both force signs and a tail estimate. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1209) · [arXiv 2206.13789](https://arxiv.org/abs/2206.13789)

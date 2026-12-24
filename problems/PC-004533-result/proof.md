# Dipole extinction of a depleted InSb sphere from a two-fluid Neumann expansion

Quasistatic two-fluid calculation for specified intrinsic density profiles at 300 K, including the polarizable depleted layer and an extension to graded radial inputs.

On removing carriers from the outer 20 nm of a 100 nm radius sphere the first peak moves from 4.75 to 5.60 in units of $`10^{12}`$ rad/s. The low-band extinction area drops from 0.483 to 0.378 in the stated units while fractional peak-to-valley contrast rises from 0.349 to 0.522.

## Prescribed case

In vacuum use outer radius $`R=100`$ nm, background $`B=15.68`$ throughout, and equilibrium electron and hole densities each $`1.34\times10^{16}`$ per cubic cm up to radius $`a`$, zero beyond, with no through-flow at $`a`$. This is the abrupt confining-barrier limit. Use the source's 300 K parameters. In units of $`10^{12}`$ per second and nm, the triples (plasma frequency, damping, pressure velocity) are $`(60.9,1.99,1130)`$ and $`(10.7,6.67,199)`$. Compare $`a=100,90,80,70`$ with no bulk parameter change.

## Solution

Use vacuum permittivity one by scaling charge, time dependence $`\exp(-i\omega t)`$, and the dipole basis $`j_1(x_m r/a)\cos\theta`$ in the core with $`j_1'(x_m)=0`$. Expand charge and potential in this volume basis. Set

```math
X_m=\sum_s\frac{\omega_{ps}^2}{\beta_s^2 q_m^2-\omega^2-i\gamma_s\omega},\qquad q_m=x_m/a.
```

The weak pressure and electric forces in the continuity–Euler equation give total charge coefficient $`\rho_m=-q_m^2 X_m\phi_m`$. This follows by testing current against the gradient of the basis, integrating continuity with zero normal current, and using the zero normal derivative on the test function. One need not impose zero normal electric field.

For total mobile dipole $`p`$, the core potential is the sum of the particular solutions $`\rho_m/(Bq_m^2)`$ times their basis functions and a uniform term $`-Fr\cos\theta`$. Put $`t=(a/R)^3`$, $`g=3/(B+2)`$ and $`\eta=2(B-1)/(B+2)`$. Then

```math
F=g E_{\rm ext}+[2-\eta t]p/(4\pi Ba^3).
```

Indeed in a uniform infinite dielectric the dipole potential outside the core is $`p\cos\theta/(4\pi Br^2)`$, so matching its derivative at $`a`$ supplies the factor two. The outer dielectric boundary adds the regular potential $`\eta p r\cos\theta/(4\pi BR^3)`$ by matching potential and normal displacement at $`R`$. The external mobile moment is $`gp`$.

The radial integral of $`r^3 j_1(q_m r)`$ is $`a^2j_1(x_m)/q_m^2`$ by the Neumann condition. The radial squared norm is $`a^3(1-2/x_m^2)j_1(x_m)^2/2`$ by the Bessel recurrence. Eliminating $`\phi_m`$ gives

```math
D=p/(4\pi a^3F)=\sum_m\frac{2X_m}{3(x_m^2-2)(1+X_m/B)},\qquad
A=\frac{\alpha}{4\pi R^3}=\frac{B-1}{B+2}+\frac{tg^2D}{1-(2-\eta t)D/B}.
```

The tail is $`O(m_{\max}^{-3})`$ at bounded frequency. In the local limit the weights sum to $`1/3`$ by the gradient norm of $`r\cos\theta`$, recovering the ordinary homogeneous dielectric result at $`t=1`$. The low branch derives from the two opposite-sign density contributions between the two pressure poles of a given radial mode in the lossless continuation. It disappears as a distinct branch for equal velocities since the two fractions combine.

## Observables

Use $`Y=\omega\Im A`$ (extinction divided by $`4\pi R^3/c`$ with the frequency conversion understood). Measure the band area from zero to the first following minimum and contrast $`1-Y_{\min}/Y_{\max}`$. The area includes tails, avoiding a line-shape fit.

|a in nm|peak|minimum frequency|height|area|contrast|
|---|---|---|---|---|---|
|100|4.75|9.89|0.07498|0.48291|0.34933|
|90|5.11|11.06|0.06517|0.44543|0.43432|
|80|5.60|12.48|0.05242|0.37822|0.52189|
|70|6.26|14.26|0.03885|0.29477|0.60976|

The script uses a 0.01 frequency grid and trapezoids. Doubling 48 roots to 96 reproduces the table. Even at the last minimum $`\omega R/c<0.005`$. The smaller carrier volume reduces the absolute signal despite increased relative prominence.

For graded inputs one explicit continuation of this constitutive convention uses displacement fields $`\xi_s`$, induced density $`-\nabla\cdot(n_s\xi_s)`$, kinetic weight $`m_s n_s`$ and compression energy density $`m_s\beta_s^2|\delta n_s|^2/(2n_s)`$. Project the resulting mass, friction and compression forms onto radial and poloidal dipole vector elements, restrict to occupied regions, and add Coulomb energy of $`\sum e_s\delta n_s`$ with the same dielectric boundary. Inverting stiffness minus $`\omega^2`$ mass minus $`i\omega`$ friction with force $`g e_s n_s E_{\rm ext}`$ gives the same dipole observables. The tabulated trends are specific to the prescribed steps.

## Context and sources

I use the bulk InSb data and hard-wall hydrodynamic model of Maack and collaborators. I add the internal depletion boundary, the dielectric reaction term and explicit frequency, weight and visibility comparisons. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4533) · [arXiv 1712.08580](https://arxiv.org/abs/1712.08580)

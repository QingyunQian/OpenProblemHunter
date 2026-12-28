# Refined opposite-pole delays for a planar wall crossing a screened sphere

All rows have a grid sequence, empirical second-order shifts and recomputed integrated deficits. For R = 4 the new absorber starts 51 units beyond the sphere, so twice the separation exceeds the full duration of 97.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10029#issuecomment-8117321068) identified the finite-grid bias and the missed late switch.

I use a quartic wall and a rigid uniform sphere. This gives a benchmark for a relativistic incident plane, with a directly calculable clock waveform. I distinguish *temporary* retention of the old sign on the downstream cap from a permanently bound remnant. The latter cannot be inferred from a suppressed field at the center.

## Equations and parameters

Take $V=\lambda(\phi^2-\phi_0^2)^2/4+\rho(\mathbf x)\phi^2/(2\Lambda^2)$ in natural units. Put $d=\sqrt{2/\lambda}/\phi_0$, scale both space and time by $d$ and write $a=\phi/\phi_0$. In cylindrical coordinates
$$
 a_{tt}=a_{rr}+r^{-1}a_r+a_{zz}+2a(1-a^2)-g\,\mathbf1_{r^2+z^2<R^2}a ,
\quad R=R_{\rm body}/d,\quad g=\rho_{\rm body}d^2/\Lambda^2 .
$$
Density and coupling are thus exactly degenerate at fixed radius. The incident field is $\tanh[\gamma(z-vt)]$. Set zero time at the unperturbed center crossing. All incidence directions on this spherical target are rotations of this problem. A station with radial direction making angle $\theta$ to the velocity samples $(R\sin\theta,R\cos\theta)$. Inclination matters even for identical clocks. For a clock sensitivity denoted by $K$ in the convention $\delta\ln\nu=K\phi^2/\Lambda^2$, subtract the static field locally. The waveform is
$$
 (K\phi_0^2/\Lambda^2)\,[a(t)^2-a_{\rm static}^2] .
$$
The sign of the scalar is not itself a clock signal. In an infinite medium the local minimum changes from $\pm\sqrt{1-g/2}$ to zero at $g=2$. At $g>2$ the core attenuation length in the small-field limit is $1/\sqrt{g-2}$. In a finite sphere the regular solution scales as $\sinh(\sqrt{g-2}\,r)/r$ there. Strong suppression of either sign is expected when $R\sqrt{g-2}\gg1$.

## Time-domain solution

Begin at $t=-(R+6)/v$. The revised C++ calculation relaxes the static deficit directly on the propagation mesh by red-black overrelaxation to a maximum unrelaxed update below 10⁻¹³. Set the static deficit to zero beyond an auxiliary rectangle extending 14 units past the radius, where the static massive tail is small. Multiply by the incident kink for initial data. Advance the **difference** from the exact incident wave, so no vacuum lattice phase error drives the distant wall. Use axial centered differences and radial fluxes at cell faces (zero area on axis), a centered leapfrog with step $0.35h$, and a volume-weighted $4\times4$ subcell integration of the matter jump. The radial centers are half a step from the axis. Continue through $(R+6)/v+5$ except at $R=4$, where the endpoint is 57. The [revised solver](refine.cpp) accumulates upstream pole, center, downstream pole and equator statistics online. The output summarizes zero times by linear interpolation, final fields, crossing counts and the downstream integrated deficit $\int(a_{\rm start}^2-a^2)dt$.

The incoming dressing overlaps the wall by an exponentially small tail on the surface at initialization. The boundary layer damps only the difference field, beginning five units inside the box edge. A preliminary smaller box changed delays appreciably. In the reported interacting runs the layer starts more than half the simulated duration away from the sphere: for $R=2,v=0.25$ that distance is 38 versus elapsed time 69. In the continuum no signal from the sphere can then return from the layer during the calculation. The static dressing has a decaying tail rather than compact support. The spatial checks below are empirical and do not certify all lattice errors.

## Outcomes

Here are the finest-grid values ($h=1/25$). The deficit is the downstream integral to the stated endpoint. Time is in wall widths divided by light speed. Free downstream crossings are $R/v$.

|R|g|v|upstream|equator|downstream|deficit|
|---|---|---|---|---|---|---|
|2.0|0.4|0.25|-8.8293|-1.3318|9.8439|8.3408|
|2.0|4.0|0.25|-11.7973|-3.7581|21.4083|4.8582|
|2.0|12.0|0.25|-12.9615|-4.2841|25.2749|1.7360|
|2.0|4.0|0.55|-4.6733|-1.5018|7.9331|2.1731|
|1.0|4.0|0.25|-6.2569|-1.8735|7.3857|6.7252|
|4.0|4.0|0.25|-20.9601|-6.8895|48.2580|2.1322|

### Downstream convergence and uncertainties

|R,g,v|1/5|1/10|1/15|1/20|1/25|extrapolation|change estimate, up / eq / down / deficit|
|---|---|---|---|---|---|---|---|
|2, 0.4, 0.25|9.4396|9.7689|9.8195|9.8365|9.8439|9.8572|0.001097 / 0.005023 / 0.01327 / 0.0007022|
|2, 4, 0.25|19.7882|21.1253|21.3175|21.3829|21.4083|21.4535|0.002468 / 0.009673 / 0.04518 / 0.001851|
|2, 12, 0.25|23.1915|24.9061|25.1561|25.2415|25.2749|25.3344|0.002766 / 0.008358 / 0.05947 / 0.003426|
|2, 4, 0.55|7.7690|7.8995|7.9220|7.9305|7.9331|7.9377|0.0003972 / 0.0002679 / 0.00463 / 0.0003908|
|1, 4, 0.25|7.0545|7.3148|7.3605|7.3777|7.3857|7.4000|0.001101 / 0.003835 / 0.01426 / 0.001556|
|4, 4, 0.25|42.9416|47.1709|47.9090|48.1505|48.2580|48.4490|3.2e-05 / 0.006232 / 0.1911 / 0.01224|

The last column estimates discretization shifts on the **finest grid**. For two finest spacings $h_c,h_f$ use $|X_f-X_c|/[(h_c/h_f)^2-1]$ and the signed version added to $X_f$ for the downstream extrapolation. This assumes a leading quadratic error, consistent with the time step and smooth-region stencil. Interface quadrature and half-cell sampling may violate that assumption. The shifts measure sensitivity, without certifying a bound. The [full grid sequences](refined.txt) include the other crossings, deficit and sign counts. Near-axis poles use the first half-step radial center, the equator uses the average of the adjacent radial cells, and the deficit uses the step sum before the stop time. The free control at $v=.25$ gives 8 downstream and about 7.746 for the deficit, consistent with $2/(\gamma v)$.

At radius two with $g=4,v=.25$, the pole-to-pole interval is about 33 compared with 16 without coupling. Continuity forces a zero on the sphere while the poles have opposite signs. The faster run has a smaller rear delay. At fixed radius and speed the three increasing couplings suppress the downstream static field and decrease the integral despite the later switch. The absolute clock signal also contains the coupling prefactor.

All three surface probes switch once in the revised windows. In particular the refined $R=4$ solutions still have the old downstream sign at 45, and their tabulated deficits include the later switch. The coarse crossing near 42.94 is not a reliable estimate. Central sign counts can be large in the strongly suppressed interior. They do not count incident walls.

These are finite-time results for the specified planar, uniform-sphere problem. They show surface transmission with transient attachment, not a proof of absence of stable remnants everywhere. Slow Galactic velocities, finite curved walls, internal layering and gravitational effects are outside this scan. For the environmental suppression and prior dynamical context see [Stadnik](https://arxiv.org/abs/2006.00185) and [JHEP 03 (2022) 207](https://arxiv.org/abs/2105.01894).

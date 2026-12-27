# Transmission, transient attachment and opposite-pole timing for a screened sphere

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

Begin at $t=-(R+6)/v$. Solve the spherical static equation by radial finite volumes with Newton iteration, then relax the profile on the same cylindrical mesh used for propagation. Multiply by the incident kink for initial data. Advance the **difference** from the exact incident wave, so no vacuum lattice phase error drives the distant wall. Use axial centered differences and radial fluxes at cell faces (zero area on axis), a centered leapfrog with step $0.35h$, and a volume-weighted $4\times4$ subcell integration of the matter jump. The radial centers are half a step from the axis. Continue through $(R+6)/v+5$. The recorded arrays in [verify.py](verify.py) are `times` and `Y` (upstream pole, center, downstream pole, equator). The output summarizes zero times by linear interpolation, final fields, crossing counts and the downstream integrated deficit $\int(a_{\rm start}^2-a^2)dt$.

The incoming dressing overlaps the wall by an exponentially small tail on the surface at initialization. The boundary layer damps only the difference field, beginning five units inside the box edge. A preliminary smaller box changed delays appreciably. In the reported interacting runs the layer starts more than half the simulated duration away from the sphere: for $R=2,v=0.25$ that distance is 38 versus elapsed time 69. In the continuum no signal from the sphere can then return from the layer during the calculation. The static dressing has a decaying tail rather than compact support. The spatial checks below are empirical and do not certify all lattice errors.

## Outcomes

At $h=0.2$, in units of wall thickness divided by light speed, the first crossings are

| $R$ | $g$ | $v$ | upstream | equator | downstream | free downstream | integrated deficit downstream |
|---:|---:|---:|---:|---:|---:|---:|---:|
|2|0.4|0.25|−8.84|−1.46|9.44|8|8.20|
|2|4|0.25|−11.81|−4.00|19.79|8|4.74|
|2|12|0.25|−12.98|−4.47|23.19|8|1.66|
|2|4|0.55|−4.67|−1.50|7.77|3.64|2.18|
|1|4|0.25|−6.28|−1.98|7.05|4|6.66|
|4|4|0.25|−20.98|−7.04|42.94|16|2.00|

All three surface probes change sign once in these windows. The wall is drawn onto the near surface early because matter lowers the cost of its small-field core. On the downstream side the same energy preference delays departure. In particular for $R=2,g=4,v=0.25$ the equator switches before the free center crossing but the downstream cap retains its original sign until about 20. Between the opposite polar sign changes there must be a zero on the sphere by continuity. The interval spans about 32 time units compared with 16 without coupling. The upstream advance and rear delay cannot be represented by a translated plane with unchanged speed. The faster wall reduces the absolute rear delay. Increasing the radius to four produces a long-lived cap with a late switch still visible within the run. At the largest coupling the on-axis central field starts at about 0.010 and crosses repeatedly. Counting those small oscillations as multiple incident walls would be misleading.

At $R=2,v=0.25$ the downstream static field drops from 0.963 at $g=0.4$ to 0.420 at $g=12$. The normalized deficit decreases even while the last surface crossing moves later. Absolute clock comparisons must restore the coupling prefactor. To set a physical example choose $d=R_\oplus/2$; multiply all times by $R_\oplus/(2c)$.

## Checks and domain

For the central $g=4$ example, grids 0.25, 0.20 and 1/6 give downstream times 18.62, 19.79 and 20.38 and integrated deficits 4.55, 4.74 and 4.79. At $g=12$ the first two grids give 21.69 and 23.19. The ordering and long delays survive, with timing differences of order one or two units. For zero coupling the exact integral over infinite time is $2/(\gamma v)=7.746$ at $v=0.25$, reproduced to the printed precision in the finite window. See [run data](trace/check.txt).

These are finite-time results for the specified planar, uniform-sphere problem. They show surface transmission with transient attachment, not a proof of absence of stable remnants everywhere. Slow Galactic velocities, finite curved walls, internal layering and gravitational effects are outside this scan. For the environmental suppression and prior dynamical context see [Stadnik](https://arxiv.org/abs/2006.00185) and [JHEP 03 (2022) 207](https://arxiv.org/abs/2105.01894).

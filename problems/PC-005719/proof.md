# A driven dipolar density test and descriptive interpolation of two spinodal paths

The five coefficients fit eight coordinates of the same two curves. Intermediate samples are correlated and do not independently identify the mechanism. At 94.5 the lower offset misses by 14.14° while the predicted width 1.61° misses the observed 2.8° by 1.19°.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9929#issuecomment-8115278641) identified the linear control, offset error and differing experimental parameters.

Use the coherent regime of [2608.20327](https://arxiv.org/abs/2608.20327) and the two imaginary-time scans in [2610.28621, Fig. 6](https://arxiv.org/abs/2610.28621) at 60 nK, 200000 atoms, tight frequency 150 Hz. The directional curves are a metastability test. Neither is an equilibrium measurement of the equal-free-energy curve.

## Reading the density

Fix the camera transfer function, central wavevectors from a resolved calibration image and a smooth envelope $E$. One vector is normal to the stripes and two oblique partners add with it to zero. Trap distortion is allowed by transforming all three with a common linear map. Fit the column density jointly to $E$ times a quadratic polynomial and $E\sum_j\Re(u_j e^{iq_j\cdot x})$, convolving columns with the camera response. Calibrate density units once. This eliminates the smooth background without treating its Fourier leakage as a second family of peaks. The Gaussian envelope used below naturally suppresses the periphery.

For whitened design $C$ and pixel error norm at most $\delta$ (including basis mismatch), the error in the six real amplitudes is at most $e=\delta\|P C^+\|_2$ where $P$ selects these rows. Require full rank. Report sorted amplitudes with this error, the absolute oblique power and the signed real triad $B=\Re(u_1u_2u_3)$. Translation phases cancel and the closure error is bounded by $\prod(|\hat u_i|+e)-\prod|\hat u_i|$. A resolvable triangular droplet pattern needs all three and positive closure beyond error. For stripes require the main mode resolved and both oblique upper limits below a stated contrast floor. Two resolved peaks alone leave the class open. If all are weak, report upper limits. No normalization by a disappearing peak is needed. This tests the specified stars and cannot rule out unrelated wavevectors. A scan over templates must also account for selection error.

[The test](verify.py) uses a smooth elliptic cloud with a curved background and deterministic contamination. At contrast 0.02 the weakest triangular peak is recovered to within $0.00015$ and the stripe side peaks are below that noise scale. Contrasts $10^{-4}$ are deliberately left unresolved.

## Trapped dipolar evolution

[Program](trap.py), [two grids](trap.txt). This is a dimensionless forced-response check with deliberately mismatched templates. In a periodic square of side 24 evolve a unit-normalized wavefunction with kinetic energy $-\Delta/2$, trap $[(.26x)^2+(.32y)^2]/2$, and Hartree field obtained by applying the Fourier multiplier
$$
12+30[2-3\sqrt{\pi}Q\operatorname{erfcx}(Q)],\quad Q=.23|k|/\sqrt2
$$
to the density. This is the perpendicular quasi-2D dipolar kernel with a Gaussian transverse profile, in units absorbing the overall factors. Indeed integrating $3k_z^2/(|k|^2+k_z^2)-1$ over normalized Gaussian $e^{-.23^2 k_z^2/2}$ gives the bracket by the Gaussian integral of the reciprocal quadratic.

Prepare an unmodulated cloud by 800 normalized imaginary-time steps of .012 from the exponential of minus the trap. Apply a potential for .10 and evolve freely in the trap for another .10. Use split potential and Fourier kinetic steps. The driving phases are wave number 4.5 times the projections onto $(0,1),(\pm\sqrt3/2,-1/2)$, with phase offsets .23, −.23, 0. Write $D$ for the sum of their cosines. Use $-D$, minus the first cosine, $-.06D\exp[-((|x|-4)/.48)^2]$ or $-.003D$, respectively. Normalize by the unforced peak density and fit with wave number 4.45 and assumed envelope $\exp[-(x/3.6)^2-(y/3.1)^2]$.

|forcing|minimum, middle, maximum contrast on 192²|real closure|
|---|---|---|
|triad|.24743, .24810, .24810|.01523|
|stripe|below .000001, below .000001, .23681|below $10^{-12}$|
|peripheral|.00137, .00137, .00137|$2.57\,10^{-9}$|
|fading|.000715, .000716, .000716|$3.67\,10^{-10}$|

A .01 contrast floor retains the triad and stripe patterns and leaves both weak cases unclassified. The unforced maximum fitted contrast is below .000003. Changing from 128² with step .004 to 192² with .002 shifts each amplitude by less than .00004. Relative residuals around 11–12% include envelope mismatch. A floor here is a screening convention, without a certified pixel-error bound for the simulated density. This calculation tests finite-time detection, not equilibrium phase boundaries.

## Landau reduction

Write the main amplitude as $s_0+p$ and let $y=(|u_2|^2+|u_3|^2)/2$. Include $-\gamma\Re(u_1u_2u_3)$ with $\gamma>0$ and a positive penalty on squared oblique imbalance. At fixed $y$ both terms favor equal oblique moduli with locked sum phase. A stiff main mode gives the local energy
\[
 F=\tfrac12 Kp^2+(r_0-\gamma s_0)y-\gamma p y+u y^2+y^3/3,\quad K>0 .
\]
A smooth trap background may pin the free phases. This normal form neglects explicit linear forcing of oblique modes and uses units setting the sextic coefficient. Minimizing over $p$ gives $p=\gamma y/K$ and $F=ry-b y^2+y^3/3$ with $b=\gamma^2/(2K)-u$. Thus amplitude relaxation alone can make the quartic negative. For $b>0$ there are two local minima at $0$ and $b+\sqrt{b^2-r}$ when $0<r<b^2$. Equal free energies occur at $r=3b^2/4$, $y=3b/2$. On increasing tilt the modulated oblique branch terminates at $r=b^2$, on decreasing tilt the stripe loses stability at zero. For $b\le0$ onset at zero is continuous. A small oblique pinning field rounds continuous onset and perturbs separated minima, so an unresolved loop cannot establish a critical point.

## Out-of-fit comparison

Take $x=a_s/a_0-87$, $r=\alpha-d(x)$ in degrees. Fit a quadratic to the downward path and a line to the square root of the separation at just $x=0,2,4,6$. Fig. 6 was read from the vector paths on PDF page 7 via `pdftocairo -svg -f 7 -l 7`. On the untransformed plot, $X=157.368+65.829x$ and $Y=286.004-5.240(\alpha-30)$. Interpolate the dotted and dashed lines on half-unit abscissae. Line segments may interpolate unsampled points. The scan resolution is two degrees.

The fit gives $d=61.7-0.15x-0.125x^2$, $b=2.4318-0.15529x$. It predicts a width decreasing from 5.91 to 2.25 degrees between 87 and 93, with equilibrium tilts 66.14 and 57.99 degrees. On held-out points below 94 the pooled angular RMS error is 0.902 degrees. Width RMS errors for the fitted, constant-width and zero-width models are 1.35, 2.10 and 3.52 degrees. This is a descriptive interpolation check with correlated points.

On the same held-out interior coordinates a two-parameter linear width gives 0.907 degrees paired RMS, practically indistinguishable at this resolution. [Control fit](revised.txt). The 94.5 pair has predicted tilts 53.54/55.15 against 39.4/42.2. Of the errors, +14.14 degrees enters through the empirical lower-path offset, which is outside the Landau reduction. The width contributes −1.19 degrees to the upper error. Thus these points do not isolate a failure of the quartic mechanism. The critical range around 30–45 degrees cited for [the experiment](https://arxiv.org/abs/2608.20327) is well below the interior 55–68 degree scale of this interpolation. Atom number and tight frequency also differ (140000 and 97 Hz compared with 200000 and 150 Hz). No transfer law or independent equilibrium validation is supplied. Density continuation or a separate free-energy calculation near fading is still needed.

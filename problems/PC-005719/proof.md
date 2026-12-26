# Three-mode diagnostic and a spinodal test in a finite dipolar trap

Use the coherent regime of [2608.20327](https://arxiv.org/abs/2608.20327) and the two imaginary-time scans in [2610.28621, Fig. 6](https://arxiv.org/abs/2610.28621) at 60 nK, 200000 atoms, tight frequency 150 Hz. The directional curves are a metastability test. Neither is an equilibrium measurement of the equal-free-energy curve.

## Reading the density

Fix the camera transfer function, central wavevectors from a resolved calibration image and a smooth envelope $E$. One vector is normal to the stripes and two oblique partners add with it to zero. Trap distortion is allowed by transforming all three with a common linear map. Fit the column density jointly to $E$ times a quadratic polynomial and $E\sum_j\Re(u_j e^{iq_j\cdot x})$, convolving columns with the camera response. Calibrate density units once. This eliminates the smooth background without treating its Fourier leakage as a second family of peaks. The Gaussian envelope used below naturally suppresses the periphery.

For whitened design $C$ and pixel error norm at most $\delta$ (including basis mismatch), the error in the six real amplitudes is at most $e=\delta\|P C^+\|_2$ where $P$ selects these rows. Require full rank. Report sorted amplitudes with this error, the absolute oblique power and the signed real triad $B=\Re(u_1u_2u_3)$. Translation phases cancel and the closure error is bounded by $\prod(|\hat u_i|+e)-\prod|\hat u_i|$. A resolvable triangular droplet pattern needs all three and positive closure beyond error. For stripes require the main mode resolved and both oblique upper limits below a stated contrast floor. Two resolved peaks alone leave the class open. If all are weak, report upper limits. No normalization by a disappearing peak is needed. This tests the specified stars and cannot rule out unrelated wavevectors. A scan over templates must also account for selection error.

[The test](verify.py) uses a smooth elliptic cloud with a curved background and deterministic contamination. At contrast 0.02 the weakest triangular peak is recovered to within $0.00015$ and the stripe side peaks are below that noise scale. Contrasts $10^{-4}$ are deliberately left unresolved.

## Landau reduction

Write the main amplitude as $s_0+p$ and let $y=(|u_2|^2+|u_3|^2)/2$. Include $-\gamma\Re(u_1u_2u_3)$ with $\gamma>0$ and a positive penalty on squared oblique imbalance. At fixed $y$ both terms favor equal oblique moduli with locked sum phase. A stiff main mode gives the local energy
\[
 F=\tfrac12 Kp^2+(r_0-\gamma s_0)y-\gamma p y+u y^2+y^3/3,\quad K>0 .
\]
A smooth trap background may pin the free phases. This normal form neglects explicit linear forcing of oblique modes and uses units setting the sextic coefficient. Minimizing over $p$ gives $p=\gamma y/K$ and $F=ry-b y^2+y^3/3$ with $b=\gamma^2/(2K)-u$. Thus amplitude relaxation alone can make the quartic negative. For $b>0$ there are two local minima at $0$ and $b+\sqrt{b^2-r}$ when $0<r<b^2$. Equal free energies occur at $r=3b^2/4$, $y=3b/2$. On increasing tilt the modulated oblique branch terminates at $r=b^2$, on decreasing tilt the stripe loses stability at zero. For $b\le0$ onset at zero is continuous. A small oblique pinning field rounds continuous onset and perturbs separated minima, so an unresolved loop cannot establish a critical point.

## Out-of-fit comparison

Take $x=a_s/a_0-87$, $r=\alpha-d(x)$ in degrees. Fit a quadratic to the downward path and a line to the square root of the separation at just $x=0,2,4,6$. Fig. 6 was read from the vector paths on PDF page 7 via `pdftocairo -svg -f 7 -l 7`. On the untransformed plot, $X=157.368+65.829x$ and $Y=286.004-5.240(\alpha-30)$. Interpolate the dotted and dashed lines on half-unit abscissae. Line segments may interpolate unsampled points. The scan resolution is two degrees.

The fit gives $d=61.7-0.15x-0.125x^2$, $b=2.4318-0.15529x$. It predicts a width decreasing from 5.91 to 2.25 degrees between 87 and 93, with equilibrium tilts 66.14 and 57.99 degrees. On held-out points below 94 the pooled angular RMS error is 0.902 degrees. Width RMS errors for the fitted, constant-width and zero-width models are 1.35, 2.10 and 3.52 degrees. This is a descriptive interpolation check with correlated points.

The last two pairs at 94 and 94.5 defeat this extrapolation. Predicted lower/upper tilts at 94.5 are 53.54/55.15 against approximately 39.4/42.2. The fitted width does worse than constant width there. Thus coexistence with narrowing describes the interior, but a softening quartic alone with these low-order coefficients fails to describe the terminal bend. A vanishing primary stiffness or displacement of the optimal wavevectors would require refitting the main and oblique modes together. At the edge the data do not establish smooth merging. Resolving it requires continuation of both local minima or density and error data beyond the plotted contours.

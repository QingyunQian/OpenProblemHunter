# Mixed-current interference at sampled frequencies in two honeycomb models

At m = 0.35 the three-cycle linear spectrum is nearly flat between 1.8 and 2.2 drive frequencies. The review reports that a quarter-cycle carrier shift moves the sampled effect from +46% to about −64%, and six or eight cycles give about −25%. The tabulated bins must be read with the specified pulse.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9928#issuecomment-8115491821) discusses the limitation and motivates this revision.

Use two gapped honeycomb crystals with nearest-neighbor hopping and bond length set to one. They model a weakly staggered graphene-like sheet and an ionic hBN-like sheet. The onsite energies are $\pm m$, $m=0.35,1.15$ respectively. These define the materials of the calculation, without fitting. The two components of $b_x+ib_y=\sum_j e^{ik\cdot d_j}$ and $b_z=m$ specify $H=b\cdot\sigma$ with the three unit bonds at $0,120,240$ degrees. The physical bond embedding matters for optical matrix elements. Use filled valence, empty conduction, no dephasing, coherent evolution and a common spin factor suppressed.

## Four independent channels

Put $n=b/E$, $E=|b|$, $r=\operatorname{Tr}\rho\sigma$, $q=r\cdot n$ and $n_i=\partial_i n$. Along $\dot k=-F$, $\dot r=2b\times r$. For $D_i=n\times n_i/2$ the interband dipole operator in the fixed orbital frame is $D_i\cdot\sigma$. Indeed with $P=(1+n\cdot\sigma)/2$ this is $i[\partial_iP,P]$. The covariant derivative in the question is the off-diagonal part of the derivative of this operator, hence removes the normal term $n_i\times n_j/2$. With Brillouin averaging implicit,
\[
 J_i=-r\cdot\partial_i b,\quad T_i=-q\partial_iE,\quad
 I_i=-\frac{d}{dt}(r\cdot D_i),\quad
 A_i=\tfrac12 q\sum_j F_j n\cdot(n_i\times n_j),\qquad
 M_i=-\tfrac12\sum_j F_j r\cdot(n\times\partial_i\partial_j n).
\]
Inserting the equation for $r$ in $I$ gives $I=J-T-A-M$ exactly. In the program $I$ is evaluated independently by integration by parts. The combination needed for $M$ follows from differentiating $b=En$ twice, dropping the term parallel to $n$. No band phases are chosen. In particular a large curvature by itself need not make the mixed current large. A normalized texture following a great circle at constant angular speed along the active coordinate has vanishing longitudinal covariant second derivative, even with coherence.

## Polarization

Each term transforms as a polar vector under spatial symmetries with the drive transformed too. The two orientation signs in the curvature contribution cancel under reflection. A pulse along the mirror bond gives purely longitudinal emission from each channel and identically zero $A$. For a monochromatic circular drive and a symmetry-respecting periodic response, $J_c(t+P_{\rm cyc}/3)=R_{2\pi/3}J_c(t)$ for each channel. Fourier coefficients with convention $e^{ih\omega t}$ must have rotation eigenvalue $e^{-2\pi ih/3}$. Multiples of three vanish and orders $3l\pm1$ have opposite helicity. In a centrosymmetric crystal a half-cycle inversion additionally removes even harmonics, under the corresponding temporal assumption. A finite pulse has no exact time-shift symmetry. Its apparent forbidden peaks and ellipticity must be tested separately.

## Pulse and quantitative comparison

Set $k=k_0+0.45 W(t)(\sin\omega t,-c\cos\omega t)$, $W=\sin^2(\omega t/6)$ on three cycles with $\omega=1.15$, $c=0,1$ for linear and circular. Use $X_h=\int W X e^{ih\omega t}dt/\int dt$. A common radiation factor $(h\omega)^2$ cancels in each ratio. Define $C=2\operatorname{Re}(J_h-M_h)^\dagger M_h$ and $D=|J_h|^2-|J_h-M_h|^2$. These are coherent decomposition effects with the same evolved state. The following are second-harmonic results. The four channel columns, cross term and removal effect are divided by $|J_h|^2$. Circularity is $2\operatorname{Im}(X_x^* X_y)/|X|^2$.

|m|drive|transport|interband|anomalous|mixed|C|D|circularity M / J|
|---|---|---|---|---|---|---|---|---|
|0.35|linear|.1393|1.205|0|.4484|.0120|.4603|0 / 0|
|0.35|circular|.4445|3.644|.1280|.3059|−.6705|−.3647|.522 / .621|
|1.15|linear|.00091|.9084|0|.01094|.1367|.1477|0 / 0|
|1.15|circular|.00014|.7925|.00019|.01274|.1985|.2113|−.901 / −.957|

The weakly staggered entries describe only those pulse parameters. In the ionic circular case a 1.27% isolated intensity produces a 21.1% net effect. At order three in weakly staggered circular driving the mixed and total circularities even have opposite signs, but this finite-pulse peak is weak. [All seven orders](trace/check.txt) include absolute strengths. Very large ratios in nearly dark orders measure cancellations and are sensitive to small denominator errors.

The reciprocal grid is uniform in the primitive coordinates dual to $d_2-d_1,d_3-d_1$. Fourth-order Runge-Kutta evolution and periodic-endpoint quadrature at three joint resolutions give maximum complex channel change below $1.1\,10^{-8}$ on the last refinement and independent sum error below $3\,10^{-9}$ there. These are empirical checks. This comparison extends the four-channel framework of [2111.08669](https://arxiv.org/abs/2111.08669) and complements the [MoS2 example](https://arxiv.org/abs/2206.11935). It establishes no ordering for realistic multiband spectra outside these models.

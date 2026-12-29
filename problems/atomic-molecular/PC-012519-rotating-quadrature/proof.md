# A rotating photoelectron harmonic reads the orthogonal quadrature

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Observable

There is a positive answer in the bright-field limit, with **both** components in the same few-cycle circular mode. Choose an unpolarized isotropic atomic target and record a full azimuth in the polarization plane. Reference the carrier phase of the displacement to the pulse envelope. Define the complex field sample relative to this coherent reference as

$$
 z=1+X+iY=R e^{i\delta}.
$$

Here $X,Y$ are the in-phase and orthogonal fluctuations in units of the coherent field. They refer to one optical mode. They are not noise in two orthogonal polarizations. Use one central frequency, about 800 nm. A concrete vector potential in atomic units is

$$
 A_x+iA_y=(F_0/\omega)\,z\,\mathrm{sinc}^4(0.95\,\omega t/4)\,e^{i\omega t},
 \qquad E=-\dot A,\qquad \mathrm{sinc}\,u=\sin(u)/u.
$$

The analytic combination has frequencies from $0.05\omega$ to $1.95\omega$ by convolution of four rectangular spectra. Thus phase rotation of this single broadband mode really rotates the real driving vector. There is no additional harmonic beam. Choose the sign of the phase coordinate by calibration.

For a rotationally invariant initial state, rotating the drive conjugates the time evolution by the corresponding rotation operator. This follows directly from the dipole Hamiltonian $H_0+\mathbf r\cdot\mathbf E$. The resulting electron distribution obeys
$P_z(p_\perp,\theta,p_z)=P_R(p_\perp,\theta-\delta,p_z)$, even for a central interaction during the outgoing motion. An azimuth-independent acceptance window preserves that property. Write $J$ for accepted yield and define

$$
 H=-\langle e^{i\theta}\rangle_{\rm electrons}.
$$

A coherent-only calibration at field $F_0 R$ gives functions $J_0(R),H_0(R)$, where the latter symbol now denotes the calibrated harmonic. Rotation gives $J=J_0(R)$ and $H=e^{i\delta}H_0(R)$. On a monotone yield branch with nonvanishing first harmonic use

$$
 \hat R=J_0^{-1}(J),\qquad
 U=\frac{H/H_0(\hat R)}{|H/H_0(\hat R)|},\qquad
 \boxed{\hat Y=\hat R\,\mathrm{Im}\,U},\quad
 \hat X=\hat R\,\mathrm{Re}\,U-1.
$$

The noiseless inverse separates the two components to all orders. At the operating point, the derivative of $\arg[H/H_0(R)]$ with respect to $X$ vanishes and its derivative with respect to $Y$ is one. The amplitude-dependent reference phase matters in the presence of Coulomb deflection. A monotone region of a normalized radial observable can replace yield if independently calibrated. No knowledge of the BSV sample enters this inverse.

## A nonzero harmonic in a strong-field calculation

Covariance alone would be useless for a flat angular spectrum. Here is an explicit calculation for hydrogen $1s$ with $F_0=0.055$ and $\omega=0.057$ in atomic units. The field is in the nonperturbative crossover, $\omega\sqrt{2I_p}/F_0\simeq1.04$. Use direct length-gauge strong-field approximation with a Volkov continuum. The Fourier ground-state amplitude is proportional to $(1+q^2)^{-2}$, so its dipole is proportional to $\mathbf q/(1+q^2)^3$ up to a complex constant. Evaluate

$$
 P(\mathbf p)\ \propto\
 \left|\int dt\
 \frac{\mathbf E(t)\cdot\mathbf q(t)}{[1+q^2(t)]^3}
 \exp\left(i\!\int^t\frac{1+q^2(s)}{2}\,ds\right)\right|^2,
 \qquad \mathbf q=\mathbf p+\mathbf A.
$$

The overall constant cancels in normalized moments and relative yield. For real $z$, reversing time reflects $A_y$ and leaves $A_x$ unchanged. Reflecting $p_y$ therefore conjugates the amplitude up to a sign and constant phase. This makes the first harmonic real in this approximation. Its sign and size require evaluation.

Integrate $p_\perp\,dp_\perp\,dp_z$ for $0.25<p_\perp<1.85$, $|p_z|<0.12$, accessible by a momentum slice. Reflection in $p_z$ allows positive-half integration. [The output](check.txt) uses 64 azimuths, 112 radial midpoints, two positive axial midpoints and 2400 time samples to the second envelope zero on either side. For the convergence check these become 84, 184, 4 and 4800 with a window out to the third zero. Simpson integration supplies the running Volkov phase terms.

| $R$ | $\delta$ | Relative yield | $\lvert H\rvert$ | $\arg H$ (rad) |
|---:|---:|---:|---:|---:|
| 0.90 | 0 | 0.3315 | 0.5116 | 0 |
| 1 | −0.052 | 1 | 0.4924 | −0.052 |
| 1 | 0 | 1 | 0.4924 | 0 |
| 1 | 0.052 | 1 | 0.4924 | 0.052 |
| 1.10 | 0 | 2.545 | 0.4731 | 0 |

The phase-shifted cases were integrated again. No numerical rotation was used for this check. At $\delta=0.021$ the refined grid changes the harmonic modulus by less than 0.015% across the three tested radii and relative phase errors are below $10^{-4}$ rad. The yield increases on all ten calibration intervals. At fixed $X=0$ changing $Y$ from $-0.026$ to $+0.026$ leaves $R$ fixed and produces a rotation $2\arctan(0.026)$. Amplitude fluctuations alone keep the angle zero, even as the yield varies by almost eightfold. The preferred time of ionization comes from the envelope. In a many-cycle circular field azimuthal averaging can instead suppress the first harmonic.

## Shot test

At fixed $R=1$ the leading standard deviation of the sample angle from $N$ accepted electrons is
$\sqrt{\langle\sin^2\theta\rangle/N}/|H|=1.400/\sqrt N$ radians. Roughly 2900 accepted electrons thus give noise comparable to a 2.6% orthogonal fluctuation. This is a sensitivity budget. It is not an estimate of how many electrons the original apparatus detected. Rotation by an unknown shot-dependent carrier phase is degenerate with $\delta$. One needs phase locking or an independent coherent-reference measurement and must include its variance.

For each noise setting simulate 30000 independent macroscopic field samples. Interpolate the calculated angular spectra in $R$, rotate onto fixed detector bins by periodic linear interpolation, and draw independent Poisson counts. Invert total yield and angular centroid using only those counts, clipping the yield inverse at calibration endpoints. The signal generator uses the injected phase only to build the detector distributions. The inverse receives no phase or amplitude labels. The synthetic Gaussian widths are illustrative, including a percent-scale benchmark motivated by Ma et al. They do not constitute a quantum-state fit. Only samples within the field calibration range are simulated, at most one removed per set.

| RMS $X,Y$ | Mean count at $R=1$ | RMS error in $Y$ | Correlation with $Y$ | Correlation with $X$ |
|---|---:|---:|---:|---:|
| 0.026, 0 | 10000 | 0.0141 | undefined | 0.003 |
| 0, 0.026 | 10000 | 0.0140 | 0.881 | undefined |
| 0.026, 0.026 | 1000 | 0.0448 | 0.500 | −0.013 |
| 0.026, 0.026 | 10000 | 0.0141 | 0.879 | −0.012 |
| 0.026, 0.004 | 10000 | 0.0142 | 0.273 | −0.012 |
| 0.004, 0.026 | 10000 | 0.0140 | 0.881 | −0.010 |

Thus even an amplitude-noise control with strongly fluctuating yield does not produce a signed phase channel. The *variance* of the estimator still has count noise dependent on yield. Calibrate it conditional on intensity, or use the cross moment of two independently thinned electron samples with separate angle estimates and a common independently calibrated radius. Correct any residual finite-count bias with coherent controls. Low counts, imperfect mode overlap, space charge, detector asymmetry and carrier jitter can all defeat a practical measurement.

## Scope and prior art

[Dietrich, Krausz and Corkum](https://opg.optica.org/ol/abstract.cfm?uri=ol-25-1-16) proposed using electron direction to measure a circular pulse's absolute phase. The additional result here is the calibrated joint response and its inversion for **same-mode displaced BSV**, with an explicit phase-channel null for pure amplitude fluctuations and a finite-count separation test. [Ma et al.](https://arxiv.org/pdf/2610.31811) report amplitude noise in xenon and pose the phase question. [Li et al.](https://arxiv.org/abs/2610.16077) use different colours. The solution changes pulse duration and polarization relative to Ma et al. It predicts an observable in the stated same-colour class and makes no claim of a signal in their unmodified data.

The angular covariance is independent of the Volkov approximation. Contrast, count budget and yield calibration are model- and target-dependent. The illustration neglects depletion, continuum Coulomb effects and focal averaging. Real calibration must include these. The field treatment assumes a bright stochastic displacement per shot and negligible back-action. This is no simultaneous projective measurement of conjugate quantum observables and makes no claim of sub-vacuum resolution.

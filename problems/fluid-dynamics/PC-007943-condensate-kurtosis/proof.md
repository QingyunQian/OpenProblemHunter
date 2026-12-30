# How common vortex circulation separates longitudinal and transverse tracer kurtoses

**Partial result.** The winding reconstruction gives a positive longitudinal component for the sampled ensembles. Full density-weighted fields give negative longitudinal excess in all five ensembles. The observed plateau and second moments are not reproduced. For the paired estimate H = 0.262 the 95% bootstrap interval is [−0.016, 0.590]. In the cutoff ensemble H = 0.065 and the longitudinal excess falls from 0.47 to 0.33. These data do not establish a robust winding contrast.

## A mechanism in the vortex-only field

The mechanism tested in this reconstruction is the **directional correlation of a pair of finite tracers with the same circulating flow**. A vortex between the tracers can drive them in opposite transverse directions, producing a large difference. The same vortex produces longitudinal velocities of the same sign. Its longitudinal influence largely subtracts out. In the resolved window the longitudinal fourth cumulant is then dominated by the two marginal heavy tails divided by a nearly constant variance squared. The transverse fourth cumulant has a large extra contribution from sampling the circulation jointly, which decreases as the separation increases. A positive one-point excess matters even when the two points are independent.

This answer is a finite-window mechanism with a quantitative test. We first derive it and then switch the correlations off using independently simulated phase maps. The test refers to the vortex-dominated part of the velocity. The measured second moments constrain whether this description of the full velocity is appropriate. Below we also show how a compressive flow can mask the mechanism.

### 1. Exact separation of the two effects

Let \(X,Y\) denote the respective centered endpoint velocities, projected on the **same** direction. Write \(C_{ij}\) for the joint cumulant involving \(i\) copies of \(X\) and \(j\) of \(Y\). For either component,

\[
 V=C_{20}+C_{02}-2C_{11},\qquad
 E=\frac{\kappa_4(Y-X)}{V^2}
  =\underbrace{\frac{C_{40}+C_{04}}{V^2}}_{M}
  +\underbrace{\frac{-4(C_{31}+C_{13})+6C_{22}}{V^2}}_{J}.
\]

Here \(E\) is excess kurtosis. This follows by expanding the logarithm of the joint characteristic function on the difference line. For example \(C_{22}=\langle X^2Y^2\rangle-\langle X^2\rangle\langle Y^2\rangle-2\langle XY\rangle^2\). In a finite disk the marginal distributions can change with separation even for a stationary ensemble. Both terms above are therefore evaluated separately at every distance.

As a control, keep the marginals at each distance and form their product measure. Now \(J=0\) and \(V\) changes to \(C_{20}+C_{02}\). For identical marginals the new excess equals **half the one-point excess**, positive for intermittent local speeds. Decorrelation of two points by itself does not imply a Gaussian increment. A plateau requires the ratio of the marginal fourth cumulant to the variance squared to vary little, together with a small or compensating joint term. These requirements can be tested independently of a scaling exponent.

### 2. Which joint term should depend on distance?

Use units of micrometres and milliseconds, and write \(A=\hbar/m=0.7307\). A vortex of signed winding \(q\) induces \(Aq\,\hat z\times r/|r|^2\) outside its core. A circular uniform-density probe of radius \(a\) averages this to

\[
 U_a(r)=Aq\,\hat z\times r\, f(r),\qquad
 f(r)=\frac{1}{\max(|r|^2,a^2)}.
\]

Indeed the vorticity of the averaged field is the convolution of \(2\pi A q\) times a delta function with the normalized disk. Its circulation at radius \(s\) is \(2\pi A q \min(1,s^2/a^2)\), which fixes this azimuthal velocity. This calculation is for the winding reconstruction. The full simulated measurement below uses the actual nonuniform density.

In the chord frame let \((x,y)\) be the midpoint minus the vortex position, \(h=\ell/2\) and \(f_\pm=f(x\pm h,y)\). Then

\[
 \Delta U_L=-Aq\,y(f_+-f_-),\qquad
 \Delta U_T=Aq\,[x(f_+-f_-)+h(f_++f_-)].
\]

If \(|x|<h\) the two transverse velocities have opposite signs, so their magnitudes add in the difference. Both longitudinal velocities carry the same factor \(-y\). For \(x=0\) the longitudinal increment vanishes exactly. For \(x=y=0\) and \(\ell>2a\), the transverse difference has magnitude \(4A|q|/\ell\) and its fourth power grows as \(\ell^{-4}\) upon approach. For \(a=3\), all six lengths are in that regime. The centered example alone does not estimate the ensemble. We therefore compute two additional quantities.

* For each interior winding, sum the fourth powers of its **direct** contributions over chords and windings, both with and without the restriction \(|x|<h\). The fraction with the restriction measures the importance of the geometry for individual events.
* Include all cross terms, all signs and the circular boundary when computing \(M,J\) and the actual excess of the sum. A sum of individual fourth powers would miss these cross terms.

For the wall at effective radius \(R=21.8\), a vortex at complex coordinate \(p\) has an opposite image at \(R^2/\bar p\). The ratio of distances to vortex and image is constant on the wall, so the stream function is constant there. The image is outside the probes and its disk average equals its value at the center by harmonicity. Removing the images is an explicit boundary sensitivity check.

### 3. Independent decay experiment and observables

We use the disk, drive time and frequencies, cutoff and nominal condensate fraction reported by [Zhao, Tao and Spielman](https://arxiv.org/pdf/2408.04715), Secs. on structure functions and numerics. All initial conditions and evolution parameters are generated by [simulate.py](simulate.py). No fitted kurtosis enters.

On a periodic square of side 52 with a steep circular barrier near radius 22, evolve the dimensionless-density equation

\[
 i\partial_t\psi=e^{-i\gamma(\hat k)}
 \left[-(A/2)\nabla^2+W+\mu(|\psi|^2-1)\right]\psi,
 \quad \mu=2\pi(0.55),\quad
 \gamma(k)=0.02\,{\bf1}_{|k|>k_c}.
\]

Here \(\mu\) and the potentials are expressed as frequencies. The trap is \(3\mu[1+\tanh((r-22)/0.45)]\). We initialize a smoothed disk by imaginary-time relaxation for 180 steps of 0.02, add a low-pass complex Gaussian field with nominal 2% occupation below wavenumber 2, then stir with two rods of radius 3.5, counterrotating at 25 Hz for 16 ms. Their radial positions are redrawn uniformly between 12 and 15 every 0.4 ms. We evolve for 40 ms more without the rods. For the kinetic term we use the exact spectral exponential. A local phase step for the potential and interaction gives a change \(\delta\psi\) to which the multiplier \(e^{-i\gamma}\) is applied in Fourier space. Half kinetic steps bracket the local evolution. The correction to the nonlinear step is consistent to first order in time for nonzero damping.

The rod strength and edge profile, detailed stochastic preparation and sampling mask are implementation choices. Let \(r_*\) be the smaller distance to either rod. The extra potential is \(H[1-\tanh((r_*-3.5)/w)]/2\).

| Case | States | Mesh, step | \(H/\mu,w\) | Radius draws and envelope | \(k_c\) |
|---|---:|---|---|---|---:|
| ramp | 16 | 144², 0.025 | 1.2, 0.7 | independent, abrupt | 5 |
| smooth | 12 | 144², 0.025 | 2, 0.7 | common, linear turn-on and turn-off of 3 ms each | 5 |
| coarse | 16 | 144², 0.025 | 4, 0.45 | independent, abrupt | 5 |
| fine | 12 | 192², 0.0125 | 4, 0.45 | independent, abrupt | 5 |
| cutoff | 12 | 144², 0.025 | 1.2, 0.7 | independent, abrupt | 2.5 |

The coarse and fine cases test sensitivity at the stronger drive. The narrowest cores are only marginally resolved, so the comparison does not establish continuum convergence of the turbulence statistics. The same seed numbers are reused across variants.

For each snapshot let \(\rho=|\psi|^2\), \(j=A\,\mathrm{Im}(\psi^*\nabla\psi)\), and let \(G\) be the normalized radius-3 disk kernel. The full observable is \(G*j/(G*\rho)\). To preserve additivity we Helmholtz-project the **current**, with potential projection \(kk^\top/k^2\) away from zero and the uniform mode assigned to the solenoidal part. Both currents undergo the same averaging and division by \(G*\rho\). This defines the solenoidal and potential labels in [check.txt](check.txt). Division by the filtered density can itself generate divergence. We do not assume a pure sound/vortex separation or use a kinetic-energy split of \(\sqrt\rho\,v\). The joint moments of these increments reconstruct the full kurtoses to absolute tolerance \(2\times10^{-12}\), including the mixed terms.

[extract.py](extract.py) independently obtains the signed winding from the wrapped phase differences around every plaquette centered within radius 21, excluding the wall layer. It rebuilds the velocity from the winding locations **alone** with the kernel in Section 2. No density, fitted circulation amplitude or sound-wave field is used in that reconstruction.

We sample uniformly oriented chords, with uniform midpoints conditional on both ends lying within radius 19. For each distance and each state we start with 20,000 trials from the enclosing square and keep the allowed chords. The six lengths are the three experimental side lengths and their diagonals. This samples the available interior with a range of chord centers and orientations. We weight each trajectory equally, using raw moments through degree four before centering. A second implementation in [verify.py](verify.py) evaluates each vortex directly at new random endpoints, without grid interpolation. Both use \(1\,\mu\mathrm m/\mathrm{ms}=1\,\mathrm{mm}/\mathrm s\).

### 4. The mechanism in the six-point window

The bootstrap interval includes zero. The cutoff control also shows substantial longitudinal drift, so the winding contrast is a descriptive sample statistic. The preparation and full-field checks needed for the experimental inference remain outstanding.

For a balanced comparison take the 12 shared seeds in each of the two softer drives, average the raw moments within each seed pair, then across seeds. Results by individual drive, including all the extra trajectories, are in [check.txt](check.txt). We use the two softer drives because a violently switched high barrier also produces a strong coherent potential flow. This comparison is exploratory. All five variants are reported.

| \(\ell\) | 10.60 | 11.40 | 12.60 | 14.99 | 16.12 | 17.82 |
|---|---:|---:|---:|---:|---:|---:|
| Solenoidal L | .423 | .448 | .423 | .410 | .431 | .447 |
| Solenoidal T | .601 | .589 | .563 | .440 | .407 | .315 |
| Potential L | −.331 | −.325 | −.368 | −.388 | −.408 | −.417 |
| Potential T | −.378 | −.421 | −.443 | −.497 | −.502 | −.511 |
| Winding L | .374 | .389 | .369 | .342 | .387 | .392 |
| Winding T | .532 | .525 | .510 | .332 | .271 | .167 |
| Winding \(M_L\) | .456 | .444 | .425 | .404 | .411 | .416 |
| Winding \(J_L\) | −.082 | −.055 | −.056 | −.062 | −.024 | −.023 |
| Winding \(M_T\) | .258 | .272 | .309 | .359 | .370 | .401 |
| Winding \(J_T\) | .275 | .253 | .202 | −.027 | −.099 | −.234 |
| Independent endpoints L | .406 | .417 | .417 | .416 | .427 | .430 |
| Independent endpoints T | .429 | .423 | .437 | .419 | .400 | .391 |

Three checks isolate the physical origin.

1. **Location.** In the direct calculation, between 91.3% and 96.3% of the individual transverse fourth-power weight comes from windings with \(|x|<h\). For L the fraction is 44.2–48.5%. As separation increases, the transverse weight from this class falls from 0.00648 to 0.00424 in \((\mathrm{mm}/\mathrm s)^4\). The longitudinal weight rises from 0.000565 to 0.000867. These numbers describe the single-winding geometry, with cross terms addressed next.
2. **Joint response.** In the full winding sum the L marginal and joint changes nearly cancel. Across the endpoints of the window \(M_L\) changes by −0.040 and \(J_L\) by +0.059. In T, \(M_T\) actually increases by 0.143. The strong fall of \(J_T\) by 0.509 gives the decrease in the total. Losing joint circulation across the chord therefore explains the different slopes even though the marginal excess remains positive. The independent-endpoint control retains nearly the entire L plateau and loses most of the T dependence.
3. **Field and boundary controls.** Define \(d_P\) as mean excess at the three short separations minus its mean at the three long ones, and \(H=d_T-d_L\). The winding model gives \(d_L=0.004,d_T=0.266,H=0.262\). Disconnecting the endpoints yields \(H=0.037\). Removing the images gives \(H=0.272\). Permuting the winding signs six times per trajectory while keeping the locations and total charge gives \(H=0.120\). This implicates both the individual swirl geometry and its signed spatial organization. Direct evaluation on new chords gives \(E_L=0.351\)–\(0.435\) and \(E_T=0.521\) at the shortest length versus \(0.154\) at the longest.

The winding contrasts \(H\) for ramp, smooth, coarse, fine and cutoff separately are 0.199, 0.287, 0.313, 0.172 and 0.065. The corresponding solenoidal contrasts are 0.224, 0.184, 0.268, −0.087 and 0.182. The stronger fine case is a warning against equating the projected current with the winding field. A paired bootstrap of 4,000 resamples of the 12 common seed blocks gives 95% percentile ranges of [−0.072, 0.090] for winding \(d_L\), [−0.003, 0.583] for \(d_T\) and [−0.016, 0.590] for \(H\). The finite-sample effect is visible, with substantial between-run uncertainty. The numerous chords are correlated observations within each field and do not provide independent realizations of the experiment.

### 5. Connection to the measured excess, and the role of compression

A comparison independent of the overall size of the excess uses the mean L excess as the common normalization for both projections. These are approximate readings from Figs. 3c and 4c of [the posing paper](https://arxiv.org/pdf/2408.04715), alongside the independent reconstructions. For Fig. 3c we use the **blue large-amplitude series**, described as deconvolved in the main text. The order of red and blue in the figure caption can be read the other way. The numerical values used in the comparison are printed in the source of [verify.py](verify.py). They are visual estimates with about 0.1 and 0.03 reading precision, respectively, distinct from statistical uncertainties.

| Series | Mean L | Short T / mean L | Long T / mean L | \(H\) / mean L |
|---|---:|---:|---:|---:|
| Experiment, blue in Fig. 3c | 3.05 | 1.56 | 0.61 | 0.85 |
| Published simulation, Fig. 4c | 0.76 | 0.98 | 0.54 | 0.49 |
| Independent winding reconstruction | 0.376 | 1.39 | 0.68 | 0.70 |
| Direct evaluation at fresh points | 0.389 | 1.35 | 0.64 | 0.66 |
| Projected solenoidal current | 0.430 | 1.36 | 0.90 | 0.45 |
| Independent endpoints | 0.419 | 1.03 | 0.96 | 0.09 |

The contrasts are comparable in sign and scale. **The calculation does not reproduce the absolute excesses.** Nor does the unfiltered total field in our independent runs reproduce the published velocity statistics. Its longitudinal excess ranges from −0.124 to −0.219 in the paired sample. Its mean ratio \(V_T/V_L=0.747\) is much lower than the published simulation's fitted second-order ratio 1.22 and the experimental deconvolved value about 1.6. The projected solenoidal ratio is 1.196 and the potential ratio 0.442. These are means of ratios over the six lengths, whereas the paper reports ratios of fitted amplitudes. The new variances are also smaller and have different slopes. The independent simulation is a test of the mechanism, with a compressive counterexample to any claim that all preparations should exhibit it.

One can make the required condition on compression precise. If \(S,P\) are the two increments in a projection, set \(b=\mathrm{Var}(P)/\mathrm{Var}(S)\), \(c=\mathrm{Cov}(S,P)/\mathrm{Var}(S)\) and let \(B\) be the sum of the three mixed fourth cumulants of \(S+P\), with their binomial coefficients, divided by \(\mathrm{Var}(S)^2\). Then

\[
 E_{\rm full}=\frac{E_S+b^2E_P+B}{(1+b+2c)^2}.
\]

Thus the mechanism transfers to the observed total when the L variance fraction is nearly constant and the potential and mixed corrections in L are small or nearly constant at a level leaving positive excess, while the T corrections preserve the falling joint term. For example, superposing an independent Gaussian compressive background with constant relative variance multiplies each projected excess by \((1+b)^{-2}\). A strongly coherent compressive wave can instead reverse the sign, as the raw fields show. The measured second-order ratios are consistent with a larger role for solenoidal motion than in our full fields, but do not determine \(B\).

**How much compression changes the sign?** In the paired soft-drive sample form \(S+\alpha P\), keeping the actual dependence of \(S,P\) throughout. This is a diagnostic on the same data, without changing the equations of motion or fitting a parameter to an experimental shot. The raw moment of order \(k\) is the polynomial
\[
 m_k(\alpha)=\sum_{j=0}^k {k\choose j}\alpha^j\langle S^{k-j}P^j\rangle.
\]
Thus the sign of the excess is set by a quartic,
\(m_4-4m_1m_3+6m_1^2m_2-3m_1^4-3(m_2-m_1^2)^2\).
The numerical roots in \([0,1]\) are 0.784, 0.771, 0.732, 0.741, 0.732 and 0.704 in increasing distance order, one per longitudinal component. The variances stay positive. At \(\alpha=0.2\), the longitudinal excess lies between 0.391 and 0.431 across all six lengths, while \(d_T=0.239\), \(d_L=-0.017\) and \(H=0.256\). At \(\alpha=0.5\), these values become 0.190–0.215, 0.273, 0.001 and 0.272, respectively. The plateau therefore survives appreciable nonzero compressive admixture in the measured joint distribution of the simulated fields. Above the last crossing all six longitudinal excesses are negative. The thresholds characterize this finite sample and are not material constants.

The falsifiable prediction for the original ensemble is a positive, nearly separation-independent product-marginal L excess and a large reduction in \(H\) upon independently resampling the endpoints **within each length and projection**. With phase maps, one can further test the large decrease in \(J_T\) against the smaller change in \(J_L\) after winding reconstruction. This distinguishes the proposed process from a common scale-independent multiplicative fluctuation acting on both projections. The six measured scalar kurtoses per projection do not uniquely determine the joint cumulants. The result supplies a physical explanation of the directional contrast over this window, without asserting a universal inertial-range law or a unique attribution in the absence of the original joint data.

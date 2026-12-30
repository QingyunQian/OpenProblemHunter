# A calibrated cube residual for inner dwarf rotation curves

## Decision target

For a thin dwarf disk with measurable orientation use the interval $0.35\le R<1.55$ kpc in four rings of width 0.30 kpc, centers $R_j=0.50,0.80,1.10,1.40$ kpc. Call a curve reliable when
\[
 \left[\frac14\sum_j(\widehat V_j/V_c(R_j)-1)^2\right]^{1/2}\le0.15 .
\]
The reference is the gravitational circular speed. The halos in this test are spherical, so $M(<R)=RV_c^2/G$. The tolerance concerns an RMS in speed, not a uniform 15% mass bound. We assume known center, systemic velocity, inclination and line of nodes from independent geometry. The score uses the observed cube and this geometry only.

## Observable

Use channels spaced by 4 km/s centered from −84 to 84 km/s. Retain pixels with channel sum above 14% of the maximum channel sum. At each pixel smooth the spectrum with a Gaussian of width 1.25 channels and let $h$ be its maximum, floored at $10^{-8}$ in model units. Compute $d$, the unsmoothed positive-flux centroid within 12 km/s of that peak. These operations limit sensitivity to noisy distant wings. Let $c=\cos\theta$ for disk-plane azimuth from the projected major axis and use velocities relative to systemic. Fit and score by
\[
 b_j=\frac{\sum_{j} hdc}{\sum_j hc^2},\quad
 \widehat V_j=|b_j|/\sin i,\qquad
 S^2=\frac{\sum_{j}\sum_{a\in j} h_a(d_a-b_j c_a)^2}
           {\sum_{j}\sum_{a\in j} h_a (b_j c_a)^2}.
\]
In the first fraction both sums run over retained pixels of ring $j$. Flag inadequate coverage or zero fitted power instead of dividing by zero. No truth velocity, acceleration or halo parameter enters $S$. The numerator measures power orthogonal to the projected circular harmonic, including radial and asymmetric motions. This explains why a visibly smooth but tilted velocity gradient can trigger rejection. A coherent bias *parallel* to the fitted harmonic can still pass.

## Mock experiment

The complete generator and fixed seeds are in the verifier. Use optically thin synthetic 21 cm emission on a $41\times41$ grid at 100 pc pitch, with Gaussian sky beam of FWHM 150 or 350 pc. Spectra are then perturbed by independent Gaussian noise in every voxel, with peak channel signal-to-rms ratios 15 and 40. Each of 24 independently parameterized disks is viewed at inclinations $35,50,65$ degrees and azimuths $0,45,90,135$ degrees relative to its random initial orientation, crossed with both beams and both noise levels. The mock galaxies are analytic kinematic snapshots in an explicit gravitational field, not a sample from a cosmological galaxy-formation simulation.

The field and underlying rotation are
\[
 V_c=V_0 R/\sqrt{R_c^2+R^2},\qquad
 V_b^2=\max(0,V_c^2-\sigma^2 R^2/L^2)
\]
with $V_0$ uniform from 37 to 55 km/s, $R_c$ from 0.48 to 0.96 kpc, $L$ from 0.93 to 1.30 kpc and $\sigma=6$ km/s. The subtraction is the isothermal pressure correction for a Gaussian surface density of scale $L$. We deliberately fit an uncorrected circular harmonic as an observer might when using rotation alone. The six modes below each have two calibration and two separate evaluation galaxies. Each includes a modest or substantial first angular modulation of the column density, with contrast 0.03–0.30. The noncircular amplitudes have an additional uniform factor in $[0.84,1.16]$.

| Mode | Snapshot structure |
|---|---|
| 0 | Circular, nearly symmetric |
| 1 | Lopsided, weak radial first harmonic |
| 2 | 80% baseline rotation, twofold streaming, outflow and a second spectral component |
| 3 | 90% baseline rotation, twofold streaming and asymmetric radial flow |
| 4 | 68% baseline rotation, radial outflow and a second spectral component |
| 5 | Twofold streaming with strong azimuthal projection |

The primary component is centered at $\sin i\,(v_\phi\cos\theta+v_R\sin\theta)$ with width 6 km/s. For modes 2 and 4 the second component has 26% relative peak, width 8 km/s and center at −0.4 times the primary velocity. These states allow instantaneous disequilibrium. The assessment conditions on these specific disturbances and their mixture.

## Calibration and held-out performance

On disk identities 0 through 11 minimize half the sum of the conditional false-acceptance and false-rejection probabilities, using thresholds in steps of 0.002 up to 0.8 and taking the smallest minimizer. This gives **accept $S\le0.314$**. Freeze that threshold and use the distinct disk identities 12 through 23. Each group has 576 cubes. False acceptance divides the number of unreliable curves accepted by all unreliable curves. False rejection uses all reliable curves as denominator. The rates therefore differ from contamination among accepted objects.

| Subset | False accept | False reject | Balanced error |
|---|---:|---:|---:|
| Calibration | 76/264 | 24/312 | 0.1824 |
| Held-out | 81/286 | 28/290 | 0.1899 |
| 35° | 30/101 | 7/91 | 0.1870 |
| 50° | 26/95 | 9/97 | 0.1832 |
| 65° | 25/90 | 12/102 | 0.1977 |
| Offset 0° | 31/78 | 0/66 | 0.1987 |
| Offset 45° | 14/54 | 8/90 | 0.1741 |
| Offset 90° | 0/58 | 20/86 | 0.1163 |
| Offset 135° | 36/96 | 0/48 | 0.1875 |
| 150 pc | 38/139 | 19/149 | 0.2004 |
| 350 pc | 43/147 | 9/141 | 0.1782 |
| S/N 15 | 41/142 | 15/146 | 0.1957 |
| S/N 40 | 40/144 | 13/144 | 0.1840 |

The 48 views of a galaxy are dependent. A descriptive 3000-resample bootstrap of the twelve held-out **whole galaxies** at fixed threshold gives 2.5–97.5 percentiles 0.0833–0.5360 for false acceptance, 0.0179–0.2476 for false rejection and 0.0749–0.3356 for balanced error. The range includes changes in the disturbance mixture under resampling. It understates uncertainty about the generator itself. These four offsets are measured from a random phase specific to each disk. They do not represent common azimuths.

## Line-of-nodes experiment and failure modes

Keep the threshold 0.314. Add identities 24 through 95, twelve per mode, with all 48 combinations for each disk. For the exact-angle experiment remove the random phase in the angular argument while consuming its draw to preserve the amplitudes. Measure the perturbation direction from the line of nodes so the angular argument is $\theta-\alpha$. Also analyze the original random-phase generator on these same 72 disks. In this case the actual angle is $\phi_i+\alpha$, where $\phi_i$ is the phase drawn for disk $i$. Fold the direction modulo 180° and use the nearest 45° bin with ties upward. This second experiment averages over within-bin angles and both senses of the first harmonic. As a cross-check the original 90° **offset** on these new disks reproduces the reviewer’s 133/403 and 63/461. Its distinction from both 90° rows below is the reference direction. These paired designs share noise seeds and are reported separately. All fractions below are counts of views.

|Angle|Exact FA|Exact FR|Binned FA|Binned FR|
|---:|---:|---:|---:|---:|
|0°|155/299|2/565|135/287|86/577|
|45°|0/288|218/576|28/346|115/518|
|90°|144/576|0/288|221/576|0/288|
|135°|152/329|145/535|148/423|14/441|
|All|451/1492|365/1964|532/1632|215/1824|

AUC is the probability that a randomly chosen reliable curve scores lower than a randomly chosen unreliable one, giving half credit for ties. A dash means the relevant class is absent. The first two columns refer to disks 12–23, preserving the original visual test. The other columns use disks 24–95.

|Mode|Original FA|Original FR|Exact FA|Exact FR|Exact AUC|Binned FA|Binned FR|Binned AUC|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|0|—|0/96|—|0/576|—|—|0/576|—|
|1|—|0/96|—|0/576|—|—|0/576|—|
|2|32/70|10/26|146/434|2/142|.665|198/410|92/166|.573|
|3|1/48|12/48|17/194|215/382|.790|4/266|92/310|.938|
|4|0/96|—|0/576|—|—|0/576|—|—|
|5|48/72|6/24|288/288|148/288|.001|330/380|31/196|.400|

The original mode-5 AUC was .328. Even the *ordering* fails in that mode despite pooled AUC .860 at the exact angles. To see why, write the mode-5 perturbation of projected velocity in units of its streaming amplitude times the circular template scale. The contribution is
$$
 \cos(2\theta-2\alpha)\cos\theta+
 \tfrac14\sin(2\theta-2\alpha)\sin\theta
 =\tfrac58\cos(\theta-2\alpha)+\tfrac38\cos(3\theta-2\alpha).
$$
At 0° and 90° the first term shifts the fitted rotation harmonic with no corresponding first-harmonic residual. At 45° it goes into the orthogonal harmonic. Thus a smaller residual can accompany a larger speed error. The three single-outcome modes aid pooled separation but reveal no within-mode ordering skill. This is an empirical screen for the stated mixture with known geometry. The performance does not generalize to arbitrary disturbance fractions.

## Visual comparison

Select one test disk at random per viewing, beam and noise combination, then shuffle. [Sheet 1](visual1.png) and [sheet 2](visual2.png) show the 48 unlabeled pairs in row-major order, column density at left and peak-window line-of-sight velocity at right. The visual observer was the AI assistant, using the maps alone and no truth or numerical score output. The criterion was a reasonably regular H I disk with a centered velocity gradient roughly along the major axis. A disk close to round can pass with a smooth centered gradient. This is a documented visual benchmark, not a survey of human observers. The accept/reject vector was frozen before the numerical labels were printed. For replay it is included literally in the verifier.

| Same 48 cases | False accept | False reject | Balanced error |
|---|---:|---:|---:|
| Visual | 4/20 | 2/28 | 0.1357 |
| Cube score | 3/20 | 2/28 | 0.1107 |

There is one fewer false acceptance in this comparison. The sample is too small to establish a general ranking. The advantage of the scalar diagnostic is that its threshold and failure probabilities can be recalibrated reproducibly. This comparison concerns the original random-phase views only.

No instantaneous gas-only score can guarantee recovery in arbitrary disequilibrium. Hold the instantaneous emissivity, velocity and dispersion fields fixed and change the external spherical potential. The projected cube is unchanged, while the radial fluid acceleration changes by the difference of the gravitational forces. Both are admissible initial states of the gas equations. A change of potential can move the same measured curve across the error threshold. This explains why the mock population, orientation uncertainties, beam, noise and estimator must accompany the reported calibration.

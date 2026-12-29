# Finite-entropy first-swing instability of a condensate in a translating trap

A translating trap can reach a critical phase gradient **well before the trap speed equals the maximum current per atom**. The first acceleration overshoots the steady phase gradient. Further, near unit filling a finite-entropy gas has a reduced current at the same phase gradient. Combining these two effects gives the measured scale and depth dependence. The calculation below has one common thermodynamic parameter and no fitted horizontal or vertical shift. It gives a concrete possible cause and a protocol to test it. Speed data alone do not demonstrate that this is the unique cause.

## Which velocity is measured?

Use a collective coordinate \(X\) for the moving Rb cloud, lattice spacing \(d\), phase difference \(p=qd/\hbar\), and the flow energy per particle \(e(p)\) at the controlling unit-filling region. Take constant entropy up to instability, assume a coherent displacement with negligible damping over the first swing, and a translating harmonic potential \(m\omega^2(X-vt)^2/2\). A phase-twisted, translated wave packet has canonical momentum \(\hbar p/d\) per atom. Equivalently integrate the Josephson equation with the restoring force of the translated trap. The equations are
\[
 \dot X=(d/\hbar)e'(p)=j(p),\qquad
 \dot p=-m\omega^2d(X-vt)/\hbar.
\]
For a constant-speed launch from rest \(p=0,X=0\), the comoving first integral is
\[
 \tfrac12m\omega^2(X-vt)^2+e(p)-e(0)-\hbar vp/d=0 .
\]
If the stable branch ends at \(p_c\), with \(j\) increasing up to it, the first turning point reaches \(p_c\) at
\[
 \boxed{v_*=\frac{d[e(p_c)-e(0)]}{\hbar p_c}
             =\frac1{p_c}\int_0^{p_c}j(p)\,dp.}
\]
Indeed the last average increases with its upper limit, so for lower launch speeds the trajectory turns earlier, and for higher ones it enters the unstable branch. A parabolic band gives half the endpoint velocity. For \(j\propto\sin p\) at \(\pi/2\) the factor is \(2/\pi\). Neither the trap frequency nor a fitted time occurs in the threshold. The frequency controls **when** it is reached.

This mechanism is specific to a trap translated through a stationary lattice. A moving lattice imposing quasimomentum, as in [Mun et al.](https://arxiv.org/pdf/0706.3946), need not follow this first integral. Above threshold the negative phase stiffness amplifies long-wavelength distortions, breaking coherent transport through the near-integer shell. Loss of stability early in the motion explains how the trap can leave the cloud near the starting end. The model estimates onset, without a calculation of the subsequent incoherent distribution or molecule association probability.

## The current law

Use the one-band nearest-neighbor Bose–Hubbard model in three dimensions. Approximate the limiting shell by a homogeneous unit-filling fluid. I use an isentropic product-state variational calculation. The assumption is that a local equation of state applies during the first swing, with the normal component included in the mass per transported particle. This is a reduced description of a trapped gas.

In units of the hopping \(J\), minimize the per-site energy at specified mean occupancy \(n=1\) and site entropy \(\sigma\) in units of \(k_B\),
\[
 \mathcal E=\tfrac12 (U/J)\langle \hat n(\hat n-1)\rangle
       -(4+2\cos p)|\langle b\rangle|^2 .
\]
The coefficient counts the two transverse axes and the twisted longitudinal one. Write \(z=4+2\cos p,\ \psi=\langle b\rangle\) real. Variation gives a Gibbs state of
\[
 H_s=(U/J)\hat n(\hat n-1)/2-\mu\hat n-z\psi(b+b^\dagger).
\]
Solve simultaneously for \(\psi,\mu,T/J\) (temperature in energy units) from self-consistency, density and entropy. Follow the superfluid branch connected to the positive condensate at zero twist. Its energy is \(\langle H_s\rangle+\mu n+z\psi^2\). By stationarity at fixed constraints
\[
 j(p)=2Jd\,\psi(p)^2\sin p/\hbar
\]
at unit filling. Thus the physical velocity includes the coherence of the many-body state. A depth-independent multiplying factor on the bare band misses this dependence.

Take \(p_c\) at the first maximum of \(j\), the long-wave instability criterion in this approximation. To see it, use the local density and phase as a canonical pair in the energy functional. Linearizing density continuity and the phase equation gives characteristic speeds proportional to \(\mathcal E_{np}\pm\sqrt{\mathcal E_{nn}\mathcal E_{pp}}\) in the fixed-entropy sector. Positive density curvature and negative phase curvature give a growing mode. The code checks positive density curvature by finite differences and increasing current on 47 points through each calculated peak. This criterion ignores separate thermal modes, inhomogeneous mode structure, phase nucleation below instability and a finite growth-time requirement.

## Band calibration and measurements

Use \(m=86.91\) atomic mass units, \(d=532.25\) nm and \(E_r=\hbar^2\pi^2/(2md^2)\). Write \(s=V_{\rm mix}/E_r\). Diagonalize the one-dimensional sinusoidal lattice with diagonal \((2l+p/\pi)^2+s/2\) and nearest off-diagonal \(-s/4\) in recoil units, \(-8\le l\le8\). Extract \(J\) from the first cosine coefficient. From the smooth positive Fourier eigenvectors form the centered Wannier orbital \(w\), using a 32-momentum mesh and Fourier zero padding. Use \(U\propto(\int |w|^4)^3\) by separability. Fix the single interaction normalization by the source calibration \(U/J=34.8\) at \(s=13.8\), giving \(U/E_r=.025649(d\int |w|^4)^3\). The calculated band velocities use \(E_rd/\hbar=6775.03\) μm/s.

For the original reference curve use the supplement to [Reichsöllner et al.](https://arxiv.org/pdf/1607.06536), \(p_{\rm ref}=\sqrt{2(1-U/(34.8J))}\) below the Mott depth and the exact group velocity of the lowest band there. This is the comparison based on [Altman et al.](https://arxiv.org/pdf/cond-mat/0411047). In the variational model the current and its peak are computed together. In particular there is no shift of the Mott calibration.

The verifier contains the seven blue circle centers in Fig. 4c (arXiv PDF SHA-256 09ef7b71fdf6fd55ed5ccff3c0df52c8fcf5dd292a3ff145df48915006a348ae). Extract the circular paths with blue fill using pdftocairo -svg on page 4. In their native coordinates \(x=2540,3943\) corresponds to \(s=6,14\), and \(y=3560,2791\) to 0,400 μm/s. The diamond is an operating point and excluded. I minimize equal-weight squared velocity errors, fitting only \(\sigma\) common to all seven. The paper obtained depths at imposed speeds. These are descriptive digitized residuals, without a statistical likelihood for the fitted depths. The choice of model was informed by the shape of the published data.

## Quantitative comparison

The common fitted entropy is \(0.65955\,k_B\) per unit-filled site. The inferred initial temperature runs from 19.4 to 10.5 nK and the initial \(\psi^2\) from .666 to .470. Temperatures and entropies are **effective local model values**, without independent thermometry. Velocities are in μm/s. The last column predicts each point from a fit of the entropy to the other six, holding the model form fixed.

| \(s\) | measured | reference | bare first swing at \(p_{\rm ref}\) | finite-entropy peak \(j\) | \(p_c\) | predicted \(v_*\) | omitted-point prediction |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.779 | 220.3 | 533.1 | 302.3 | 354.1 | 1.478 | 225.4 | 227.6 |
| 7.639 | 165.2 | 429.2 | 243.8 | 263.4 | 1.431 | 167.6 | 168.3 |
| 8.324 | 132.4 | 361.0 | 204.7 | 203.7 | 1.381 | 129.5 | 129.0 |
| 8.860 | 110.0 | 315.0 | 178.0 | 163.2 | 1.330 | 103.7 | 102.8 |
| 9.470 | 83.0 | 269.2 | 151.2 | 123.1 | 1.258 | 78.1 | 77.6 |
| 9.795 | 66.3 | 247.2 | 138.2 | 104.0 | 1.211 | 65.9 | 65.9 |
| 9.989 | 55.4 | 234.8 | 130.9 | 93.4 | 1.180 | 59.1 | 59.4 |

The RMS errors of the reference, bare first swing, finite-entropy peak at the same fitted entropy and combined prediction are 227.2, 73.9, 75.6 and **4.12** μm/s. Omitting each point in turn gives **4.93** μm/s. Calibrating on the shallowest point alone gives 56.6 at the deepest. For comparison the reference displaced by exactly 3.5 gives RMS 4.86. Increasing the occupation cutoff from 10 to 14 changes tabulated entries below \(10^{-6}\). Direct recomputation at the optimum agrees with entropy interpolation within .00001 in the tabulated units. The verifier also checks the 64-momentum Wannier result and the current integral independently.

For each speed solve \(v_{\rm ref}(s+\Delta)=v_*(s)\) **after** fitting. The seven values of \(\Delta\) are 3.36, 3.54, 3.63, 3.63, 3.52, 3.41 and 3.33. Their mean is **3.49** with .11 RMS spread around it. The same calculation for the measurements gives 3.47. A straight line through the predictions reaches zero at **11.02**, versus 11.10 for the digitized data. This is an apparent offset over the observed range. The model still predicts roughly 29 μm/s at 11 itself, giving a direct way to distinguish curvature from a displaced critical point.

## Time and ramp checks

For the 38 Hz axial confinement scale in the supplement, integrate \(dt=\hbar\,dp/(m\omega^2 d|X-vt|)\) with the lag from the first integral. The first threshold turning time is 31.5–54.8 ms, compared to 444–1692 ms to transport 100 μm. At the threshold turning point the trap has moved only 3.2–7.1 μm. Maximum lag is .84–1.84 μm. This uses the initial harmonic scale, adequate as a time check but not a model of the later overlap of both traps.

For an independently variable linear ramp of duration \(t_r\), solve \(\ddot p=(m\omega^2d/\hbar)[v(t)-j(p)]\). Differentiating the comoving energy gives the threshold condition \(v_{\rm end}(p_c-\bar p_{\rm ramp})=v_*p_c\) with the ordinary time mean during the linear ramp. The verifier checks increasing \(p\) and an endpoint below \(p_c\) for these launches. At depth 6.78 the predicted threshold increases from 225 to 231 and 249 μm/s for 10 and 20 ms ramps. At 9.99 the corresponding values are 59, 60 and 61. A slow enough launch that follows the current branch would tend towards the peak-current column. Independently varying entropy by ±.05 moves the shallow prediction to roughly 212–238 and the deep one to 53–65. Measuring this ramp response, the dipole swing, and coherence at loading would test the mechanism beyond the seven-point fit. Without these checks, phase slips and other sources of reduced stiffness remain alternatives.

[References and reproducibility](README.md)

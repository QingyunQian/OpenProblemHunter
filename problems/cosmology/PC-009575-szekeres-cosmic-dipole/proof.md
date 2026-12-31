# PC-9575 · Directional obstruction in the S3 axial fit and an off-centre light-cone kSZ estimate

**Partial result.** One specified axial profile, a common positive dipole axis and a collinear observer velocity. The earlier simultaneous-fit claim and the class-wide claims in Theorems 2(3) and 3(1) are withdrawn. Non-axial velocities, twisting profiles, masks and a full survey likelihood remain open.

The former amplitude statistic omitted the directional penalty. The previous centre-based kSZ proxy is replaced by propagation from the actual observer, with a homogeneous control, angular refinement and a separate radial grid comparison. All other numerical profile comparisons in the prior version are exploratory only.

## Restricted joint fit

Use the archived four-shell S3 profile in observer.cpp with simultaneous bang time. In $c/H_0$ units the Gaussian curvature amplitude vector is $(.0608,.0196,-.0029,.0056)$ with scales $(.35,.51,.89,1.59)$, and the S amplitudes are $(.2227,.1529,-.0625,.4285)$ with scales $(.49,.61,1.09,1.55)$. The observer is on the north axis at coordinate radius $663.9/(c/H_0)$, with $c/H_0$ in Mpc. Hold the profile and position fixed. Fit the Galactic orientation $(l,b)$ and signed velocity $v$ along the axis. Rotations fixing the axis leave the geometry and observer invariant, so every full-sky scalar dipole is parallel or antiparallel to it. We test the positive branch, as also found on the velocity grid.

The objective is the sum of squared residuals in amplitude, longitude and latitude divided separately by their coordinate variances. Take the following central values and standard deviations, in degrees for angles.

| sample | amplitude or proxy | longitude or RA | latitude or Dec |
|---|---:|---:|---:|
| CMB | $0.00123357\pm0.00000036$ | $264.021\pm0.011$ | $48.253\pm0.005$ |
| CatWISE | $0.0148\pm0.0016$ | $238\pm7$ | $31\pm5$ |
| NVSS | $0.0123\pm0.0025$ | $196\pm13$ | $46\pm10$ |
| RACS-low3 | $4.07\pm0.72$ | $165.1\pm9.3$ | $-18\pm11.5$ |

The last row is in equatorial coordinates and uses the fitted velocity multiple as a proxy, with model amplitude divided by $0.00123357(2+0.85(1+0.80))$. The conversion is approximate. The code rotates the model unit vector into equatorial coordinates and averages the upper and lower posterior errors. The first three rows alone suffice. LoTSS is held out because the previously used value assumes the CMB direction. These summaries do not specify full likelihoods or correlations. The diagonal cost is a diagnostic without a significance assignment.

For the first three directions the minimum in each coordinate is the inverse-variance weighted mean, by completing the square. All three longitudes lie on an arc of length $68.021^\circ$. Any wrapped candidate that could beat cost 54 must be within $0.011\sqrt{54}$ degrees of the CMB longitude, so unwrapping around it is exact for this minimum. The two-coordinate minimum is 53.15334. Every nonnegative additional cost preserves this lower bound regardless of the radial profile or fitted amplitudes as long as the positive common-axis hypothesis holds.

The script fit.py interpolates the amplitudes obtained by ray tracing at five collinear velocities from $-115$ to $-35$ km/s. With 48 polar nodes and timestep factor 0.3 the joint minimum found is $(264.02089,48.25298)$ degrees with $v=-93.0661$ km/s. The CMB, CatWISE, NVSS and RACS amplitudes are $0.00123357,0.01492248,0.01344526,0.01393404$. The diagonal cost is $1.67607+54.17095=55.84702$ up to rounding. The 24-node, factor 0.6 run gives 55.83117. The robust negative conclusion rests on the analytic angular bound, not optimizer accuracy.

## Scatterers on the observer cone

Launch past null rays from that event and velocity ($-93.066$ km/s rounded). Label shells by background time $t=t_{\rm bg}(1/(1+z))$, not observed redshift. Stop each ray at that time by correcting the affine step. Keep its actual $(r,p,q)$, chart and tangent. At this event let $u$ be the unit vector along the continuing past ray in the comoving orthonormal triad, obtained by normalizing $(\sqrt{H}k^r,Fk^p,Fk^q)$ for spatial metric $\operatorname{diag}(H,F^2,F^2)$. Launch past rays with $k^t=-1$ and triad directions $n$. At the common emission time the observed local temperature is proportional to $T(n)=1/(-k^t_{\rm ls})$. This assumes a uniform emission temperature. Project the dipole along the direction to the observer,
$$\beta_\parallel=-3\,\frac{\int (n\cdot u)\,T(n)\,d\Omega_n}{\int T(n)\,d\Omega_n}.$$
The code uses the opposite sign before squaring. The factor 3 follows from the isotropic second moment. Average the square over the observer sky using axial symmetry. Using the actual projection avoids interpreting a transverse dipole as a radial contribution. Even the zero-distance term need not vanish for an off-centre comoving scatterer.

As in the original background Limber approximation, integrate
$$D_\ell=\frac{\ell(\ell+1)T_0^2}{2\pi}\int dz\,\frac{d\chi/dz}{\chi^2}[\sigma_T n_{e0}(1+z)^2]^2 P_\delta((\ell+1/2)/\chi,z)\langle\beta_\parallel^2\rangle.$$
Only the incident and observer light cones are traced in the inhomogeneous metric. The electron prescription, distance factors and approximate power spectrum are background inputs. This estimates a coherent contribution, without predicting the total measured kSZ.

For $\ell=3000$ the original six positive shell times plus the observer, linearly interpolating the squared projection, give $1.29575,1.28835,1.28629$ in $\mu\mathrm K^2$ at observer polar, local polar and azimuthal orders $(4,4,6),(6,6,8),(8,8,12)$. The homogeneous control at the coarsest order gives $1.14\cdot10^{-8}$. With thirteen positive shells and a smaller step the result is $1.18761$. Direct evaluation at all 77 integration midpoints with $(6,6,8)$ gives **1.14905**. The shift on radial refinement exceeds the last angular change. These are resolution checks, not certified error bars. No constraint on the full class follows.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009575/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15424#issuecomment-8231363992) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1273b98d9a83b6db53e7ed1f7504ff8279426eac/problems/cosmology/PC-009575-szekeres-cosmic-dipole) · [Sources and checks](README.md)

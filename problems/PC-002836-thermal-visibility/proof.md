# What a matched nanodiamond visibility scan can distinguish

**Answer.** In the shared Rayleigh and short-separation limit, both prescriptions give the same absorption and emission once the optical inputs and trajectories agree. A literal reading of Henkel–Folman Appendix B includes those two channels. Adding the Romero-Isart elastic channel to the same diffusion coefficient makes the two quadratic laws identical. Even when that channel is omitted, it cannot by itself explain the nearly temperature-independent, roughly fourfold difference in the low-loss exponents of the two plotted curves under constant common response and equal temperatures. A temperature swap and a separation sweep test two different effects, elastic scattering and spatial resolution. Duration scans alone cannot distinguish equal quadratic rates. We give the quantitative comparison and the conditions for identifying those effects below.

## 1. What is specified

* [Feldman et al., Appendix A and Fig. 12, pp. 13–14](https://arxiv.org/pdf/2508.14687#page=14) compare dashed Romero-Isart (RI) and solid Henkel–Folman (HF) curves. For the cryogenic panel use $10^{11}$ carbon atoms, ambient 4 or 10 K, duration 0.1 s. Their description does not specify a complete numerical optical response, both thermal histories, the exact path or the plotting code. We use the main-panel caption for the durations.
* [RI, Eqs. (9)–(11) and (28)–(29)](https://arxiv.org/pdf/1110.4495#page=8) gives a phenomenological Gaussian crossover and uses the long-wavelength coefficients for blackbody radiation. Its Table III is a separate material example. Transplanting its parameters into only one calculation would confound the comparison.
* [HF, Appendix B, Eq. (B1)](https://doi.org/10.1103/PhysRevA.110.042221) describes momentum diffusion by absorption and emission, refers to RI for the small-body coefficients and describes a Padé interpolation toward geometrical absorption. See also the [preprint](https://arxiv.org/pdf/2305.15230). It does not give a unique Padé formula there or a separate elastic term in B1. We give both conventions for elastic scattering. HF explicitly limits the diffusion approximation to sufficiently small separations.

In particular, a unique attribution of every difference in the unpublished plotting choices is underdetermined. The comparison of the stated laws, their matched numerical predictions, and tests of departures from them do not require that attribution.

## 2. Matched calculation

Use a uniform sphere with $R=(3N\,12u/(4\pi\rho))^{1/3}=513.663$ nm for $N=10^{11}$, atomic mass unit $u$ and assumed $\rho=3510$ kg/m$^3$. Use an illustrative constant passive relative permittivity $5.7+10^{-4}i$ over the thermally relevant band. This is a sensitivity benchmark, with no claim of measured cryogenic loss for these particles. Set $p=(\epsilon-1)/(\epsilon+2)$, $q_T=k_BT/(\hbar c)$. The real and imaginary parts of $p$ are 0.61038961 and $5.0598752\times10^{-6}$. To change the loss or radius use the scalings below or edit the first lines of the [program](verify.py). We assume isotropic free-space thermal radiation, independent events, locally stationary temperatures and negligible Doppler shifts, without near-field or cavity effects.

Let $x(t)=d f(t/\tau)$ be the distance between centers, with maximum $d$ and total time $\tau$. For each channel write $V/V_0=\exp(-\sum_j E_j)$, where $V_0$ includes the readout contrast. Put $B=\int_0^\tau x(t)^2dt$. For constant temperatures, RI gives

$$
 E_s=B S(T_e),\quad E_a=B A(T_e),\quad E_e=B A(T_i),
$$
$$
 S(T)=\frac{8\,8!\,\zeta(9)}{9\pi}c R^6q_T^9(\mathrm{Re}\,p)^2,\qquad
 A(T)=\frac{16\pi^5}{189}c R^3q_T^6\mathrm{Im}\,p .
$$

We retain RI's real-part convention for the elastic amplitude. Replacing its square by $|p|^2$ here makes a relative change below $10^{-9}$. HF gives $-\log(V/V_0)=\int x^2D_p/\hbar^2\,dt$. With the same small-particle coefficients $D_p/\hbar^2=A(T_e)+A(T_i)$, plus $S(T_e)$ if included. The coefficient is for one spatial direction and a diffusion term $D_p\partial_p^2$ (variance growth $2D_p$). With heating, put each temperature-dependent coefficient inside the time integral. The bath controls both incoming processes. Emission depends on the internal temperature, which need not equal either the ambient or center-of-mass temperature.

We use the smooth closed path $f(v)=\sin^4(\pi v)$ and a second closed path with piecewise constant acceleration, as in the profiles underlying HF Appendix A, (A3) and (A1). For the latter $f=8v^2$ up to $1/4$, then $1-8(v-1/2)^2$ through $1/2$, reflected about $1/2$. Integrating gives $B/(\tau d^2)=35/128$ and $23/60$, respectively. Replacing a smooth split by a hold at peak throughout would multiply a quadratic exponent by $128/35$. This is large enough to matter. Neither of the two matched calculations uses that replacement.

| T (K) | $S$ ($\mathrm{m^{-2}s^{-1}}$) | $A$ per channel (same units) | $L_T=\pi^{2/3}/q_T$ (µm) |
|---|---:|---:|---:|
|4|3,551.50|151,315|1228.0|
|10|13,547,884|36,942,066|491.2|

The size parameter $Rq_T$ is at most 0.00225 here. A small particle can still have a large path separation in wavelengths. These are independent approximations.

## 3. Finite separation and cross-section choices

Report four predictions. H is HF diffusion with just absorption and emission. R is the RI quadratic law, also HF with the matched elastic term. G applies RI Eq. (9) channel by channel using the Sec. III B 2 thermal length $2a=L_T$, i.e.
$$
 E^G_j=\int_0^\tau \Lambda_j L_T^2(1-\exp[-x^2/L_T^2])\,dt .
$$
Here $\Lambda_j$ is the corresponding $S$ or $A$ and $T$ its own source temperature. G specifies a phenomenological continuation. R and H outside their small-separation range are shown only to diagnose extrapolation. We do not identify G with the precise Figure 12 code.

For an independent physical comparison F, retain the photon recoil distribution in the same independent-event approximation. With wavenumber $k$, let
$$
 d\nu_j(k)=\frac{c k^2\,dk}{\pi^2(\exp(k/q_T)-1)}\sigma_j(k),\qquad
 \sigma_a=\sigma_e=4\pi R^3 k\,\mathrm{Im}\,p,\qquad
 \sigma_s=\frac{8\pi}{3}R^6 k^4(\mathrm{Re}\,p)^2 .
$$
These are the electric dipole cross sections in the weak-scattering limit. The first is the loss part of the dipole response, excluding elastic reradiation. We use the same absorption spectrum in thermal emission by detailed balance. Equivalently these spectra follow by resolving the two RI coefficients into Planck moments of the Rayleigh powers $k$ and $k^4$. No extra occupation enhancement or separate spontaneous high-frequency background is introduced.

For an isotropically oriented kick, averaging its relative phase gives $j_0(kx)=\sin(kx)/(kx)$. Independent Poisson counts exponentiate the characteristic function, so
$$
 E^F_j=\int_0^\tau dt\int_0^\infty d\nu_j(k)\, K_j(kx(t)),\qquad
 K_a=K_e=1-j_0,\quad K_s=1-j_0^2-\tfrac12 j_2^2 ,
$$
where $j_l$ are spherical Bessel functions. Indeed averaging the two-direction phase over a Rayleigh scattering deflection of cosine $u$ gives
$$
 1-K_s(z)=\frac38\int_{-1}^1 (1+u^2)j_0(z\sqrt{2-2u})du .
$$
The angular weight relative to uniform is $1+P_2(u)/2$. The plane-wave addition formula for $j_0$ gives the stated squares. The first terms in $K_a,K_s$ are $z^2/6,z^2/3$. Integrating them with $\int_0^\infty y^r/(e^y-1)dy=r!\zeta(r+1)$ recovers RI exactly. The same terms bound the kernels from above by $1-\cos v\le v^2/2$. Hence finite resolution in this model can only reduce the exponents relative to R. Angular quadrature checks the scattering identity independently.

For one explicit Padé sensitivity test, replace $\sigma_a$ and $\sigma_e$ by $\sigma/(1+\sigma/(\pi R^2))$ before taking their diffusion moments. This has both HF limiting cross sections. The fractional reduction in the summed quadratic absorption and emission is at most $2.71\times10^{-7}$ in the table. Indeed for either channel it is bounded by $4R\,\mathrm{Im}\,p\,q_T\,6\zeta(7)/\zeta(6)$ by averaging the cross-section ratio. The particular interpolation is ours. The two limiting conditions alone cannot fix a unique correction at intermediate radius.

## 4. Recovering the published plot separately from the matched predictions

The [figure audit](figure.py) reads the six main-panel vector paths of Feldman et al. rather than sampling a screenshot. We use their original path vertices, calibrating the horizontal axis from the 1 µm and 10 mm ticks on a logarithmic scale and the vertical axis from zero and one. See [audit output](figure_output.txt). The following two-scale description reproduces all six sets of vertices. Only two coefficients, one per **4 K** line, are fit to their respective vertices. For the remaining temperatures we re-use the two values.

Let $b=(N/10^{11})(\tau/0.1\,\mathrm{s})(T_e/4\,\mathrm{K})^6$. With $d,L$ in meters and $L=L_{T_e}$, use
$$
 -\log V_{\rm solid}=b\,285070.958\,d^2,\qquad
 -\log V_{\rm dashed}=b\,1114644.67\,3L^2
 \left[1-\frac{\sqrt\pi L}{2d}\operatorname{erf}(d/L)\right].
$$
The numbers have units $\mathrm{m}^{-2}$ and digits retained for reproducibility only. The bracket is exactly the shape of [RI Eq. (22)](https://arxiv.org/pdf/1110.4495#page=7). In fact integrating $1-\exp[-(d u/L)^2]$ over uniform $u\in[0,1]$ gives the bracket, with leading term $d^2/(3L^2)$. It corresponds to uniform occupation in separation, as for a linear ramp or triangular split-return. It is **not** the peak-hold law. Even a freely fitted depth and length in a peak-hold Gaussian give about 0.020 maximum absolute residual at the 4 K dashed vertices in the least-squares fit.

| $T_e$ | Input $N$, $\tau$ | Half-visibility separation (µm), solid / dashed | Max. absolute error, solid / dashed |
|---|---|---:|---:|
|4 K|$10^{11}$, 0.1 s|1559 / 843|0.000050 / 0.000047|
|10 K|$10^{11}$, 0.1 s|99.75 / 50.51|0.000089 / 0.000073|
|300 K|$10^7$, 0.0001 s|11.68 / 6.03|0.000095 / 0.000080|

The last column rounds up the maximum errors at vector vertices. These are numerical reconstruction residuals, with no implication of experimental precision. This comparison uses the plot's own settings, independent of §2. The 300 K case is only a scale check.

**Two distinct differences.** The curvature of the dashed 4 K tail relative to a quadratic is explained by the finite-resolution integral. The factor $3.9101$ in the *small-distance coefficients* remains after removing curvature. With identical paths, equal internal and external temperatures and a common constant response, attributing that factor solely to removal of elastic scattering would require a scattering fraction $1-1/3.9101\simeq0.744$ at 4 K. The RI slope at 10 K divided by its $T^6$ prediction would then have to be
$$
 1+[(10/4)^3-1]\,0.744\simeq11.88 ,
$$
whereas a ratio near one already reproduces the plot. The elastic term cannot explain the offset under those conditions. Nor do the coefficients in B1 and (29) supply a free factor of four. For example if the dashed line uses a linear ramp, identical quadratic prefactors would require the solid line to have $\int f^2\simeq0.08525$. This differs from both common paths in §2. A half-versus-full separation convention alone gives a factor of four, close but not exact. Path moments, temperature assignment, channel count, polarizability and geometry can trade against one another in the fitted normalization. The plot cannot establish which inputs were used. Fit agreement establishes compatibility of shapes, without identifying any hidden implementation.

## 5. Matched numerical results

For the §2 inputs, smooth path and $\tau=0.1$ s, these are dimensionless short-distance exponents followed by total predicted visibility relative to $V_0$. The H column excludes the displayed elastic term, R includes it. The G and F columns integrate the same path in §3. [Full output](check_output.txt) includes separate G and F exponents, a second path, durations and optimum-time calculations.

| $T_e,T_i$ (K) | $d$ (µm) | $E_s$ | $E_a$ | $E_e$ | H | R | G | F |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|4,4|100|0.000000971|0.0000414|0.0000414|0.999917|0.999916|0.999916|0.999920|
|4,4|300|0.00000874|0.000372|0.000372|0.999256|0.999247|0.999263|0.999472|
|4,4|800|0.0000622|0.002648|0.002648|0.994718|0.994656|0.995383|0.998668|
|4,10|300|0.00000874|0.000372|0.090912|0.912758|0.912750|0.922880|0.974986|
|10,4|300|0.033341|0.090912|0.000372|0.912758|0.882828|0.896244|0.972945|
|10,10|100|0.003704|0.010101|0.010101|0.980000|0.976376|0.976720|0.983143|
|10,10|300|0.033341|0.090912|0.090912|0.833748|0.806409|0.827736|0.949109|
|10,10|800|0.237088|0.646486|0.646486|0.274454|0.216523|0.484369|0.929002|

At 10 K and 800 µm the finite-recoil exponents are only 0.002537, 0.035554 and 0.035554. The elastic kick resolves separation earlier. At 4 K and 800 µm even the weaker F loss becomes appreciable by 5 s, with visibility 0.93551. There is no sharp separation threshold below which repeated kicks have zero effect. For a fixed separation far above all relevant wavelengths the rate approaches the event rate, and the quasiclassical $d^2$ extrapolation fails.

The program uses Gauss–Legendre integration on $0\le k/q_T\le72$ and over the two distinct quarters of each symmetric path. The discarded Planck moment for power $r\le8$ is bounded by $r!e^{-72}\sum_{j=0}^r72^j/j!/(1-e^{-72})$, using the incomplete gamma integral. Comparing 320 and 640 frequency nodes with 40 and 80 nodes per quarter changes all S, A and E exponents for R, G and F by less than $10^{-9}$ relatively. The tail bound, moment checks, analytic path moments and independent angular integral test address different errors. The convergence comparison is numerical, not a rigorous bound on all quadrature errors or optical uncertainty.

## 6. Measurements and identifiability

Normalize to a zero-separation reference with the same duration and controls. Estimate $r(d;T_e,T_i)=-\partial_\tau\log(V/V_0)$ from several durations with the same rescaled path and stationary temperatures. Check linearity first. An unknown constant contrast is an intercept. Time-dependent heating or acceleration noise can spoil the slope model. In that case use measured histories in the time integrals and interleave controls.

1. **Separate channels by temperature.** If the optical response is unchanged under the swap and absorption and emission use a common spectrum, $r(d;10,4)-r(d;4,10)$ cancels the two one-photon rates exactly, even at finite separation. It also cancels temperature-independent background. At 300 µm and 0.1 s the difference in negative log visibility is zero in H, 0.03333 in R, 0.02929 in G, and 0.00210 in F. Equivalently the R visibility difference is about 0.030 and the F difference about 0.00204. A scan at fixed bath varying just $T_i$ independently measures the emission change. Check a third temperature and verify the predicted bath residual after subtracting that change. A nonzero mixed finite difference over a $2\times2$ temperature grid rejects additive, stationary, fixed-response modeling. Actual dielectric changes require independent optical calibration or a sample-specific spectral fit.
2. **Measure the shape.** With a 10 K source, form the ratio of each channel's $r(d)/d^2$ at 800 and 100 µm. Diffusion predicts 1. The matched G model predicts 0.481 for each channel, F predicts 0.0708 for a single-photon channel and 0.0302 for scattering. Work also well below 100 µm to establish the common small-$d$ slope and include 300 µm near the roll-off. Extracting individual rates requires temperature sweeps and a baseline or spectral model. Temperature differences alone give differences of rates. Repeat with a second path of the same peak and compare after normalizing by $B$. A purely quadratic mechanism cannot change that normalized result. The variation with temperature of the separation scale is an additional check.
3. **Choose durations to retain contrast.** For two unequal positive rates $r_1,r_2$, the maximum of $|e^{-r_1\tau}-e^{-r_2\tau}|$ occurs at $\log(r_1/r_2)/(r_1-r_2)$ by differentiation. Add any common known loss rate to both. At 10 K, 800 µm, H versus G gives 0.102 s and a visibility difference of 0.210. H versus F gives 0.235 s and 0.793. This tests the failure of quadratic extrapolation, outside H's guaranteed regime. At 300 µm H and G nearly coincide at 0.1 s despite distinct origins. One separation can be misleading. For ideal independent binary fringe readout at a calibrated extremum with mean contrast $V$, variance per shot is $1-V^2$. Compare the gap with $\sqrt{(1-V_1^2)/n_1+(1-V_2^2)/n_2}$ and systematic errors on the same normalization. For the swap at 300 µm a conservative three-standard-error design for a 0.002 gap uses $2(3/0.002)^2=4.5$ million shots per setting before any overhead or common-mode benefit. This estimate illustrates why recoil shape is easier to resolve than weak scattering.
4. **Control backgrounds.** Vary residual pressure independently and extrapolate to zero pressure. Gas collisions can be nearly separation-independent over the working range (RI Sec. III B 1). Interleave unsplit spin sequences, reverse the splitting direction and check path closure. Compare acceleration spectra at fixed peak and $B$ to test internal phonon excitation as in HF. For example adjust duration inversely with the path second moment. Varying mass or radius with controlled loss gives the extra $R^6$ versus $R^3$ test. A quadratic, white force-noise exponent can be exactly degenerate with a temperature-independent diffusion coefficient. An arbitrary nuisance rate with the same temperature and separation law is unidentifiable from visibility alone. In particular, identical full diffusion models cannot be distinguished by any scan of $d,\tau$.

Thus the useful comparison is a test of the channel content and spatial kernel under controlled inputs. Different low-loss normalizations in a plot do not by themselves establish different fundamental blackbody decoherence laws.

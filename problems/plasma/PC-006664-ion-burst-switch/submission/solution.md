# Separating spectral redistribution from post-trapping decay in beam-driven bursts

PC-6664 · [Rapid decay of near-Sun ion-acoustic bursts](https://openrsi.foundation/openrsi-physics/commons/p/PC-006664/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

In twelve ion-Vlasov runs a temperature-ratio ramp after growth brings the total field below 1/e in 230 or 440 inverse core plasma frequencies, about 4.1 or 7.8 ms at 9 kHz. Neither fixed-background box crosses in 1700 units. The four-wavelength control instead builds a large low-wavenumber field. I give a three-species dispersion check and tests distinguishing loss, packet transit and redistribution.

A controlled mechanism result. Electrons are linear Boltzmann in the nonlinear runs. The ramp is imposed, and the observed packet duration is not a measured field e-fold. No attribution to a specific PSP event is claimed.

Compare sidebands and a finite-time return to a stable background at matched wave amplitude, including the total electric signal and discriminating measurements.

## A matched switch experiment

The observational and kinetic sources below give three different clocks. Mozer et al. describe a roughly 300 ms packet in their discussion of Fig. 4. The 2024 paper gives a growth estimate near 10 ms and long persistence in the one-wavelength simulation. Neither number determines the falling-edge e-fold. I ask whether a field at the quoted order of saturation can actually fall on a few-millisecond scale, allowing for the trapped ion distribution left by growth.

Use the core Debye length, inverse angular plasma frequency, core thermal speed and $T_c/(e\lambda_{Dc})$ for normalization. Evolve the sum of core and beam ion distributions by
$$
 f_t+vf_x+Ef_v=0,\qquad
 E_q=\frac{-iq\,n_q}{q^2+1.025/T},\quad n=\int f\,dv,\quad E_0=0 .
$$
Here $T=T_e/T_c$. The closure comes from Poisson with electron density $1.025(1+\phi/T)$ and $E=-\phi_x$. This retains nonlinear ion trapping while neglecting electron inertia and electron Landau damping. Start with unit-variance Maxwellians of densities $1,0.025$ and means $0,5$. Multiply by $1+5\cdot10^{-5}\cos(kx)$, $k=2\pi/100$. In a four-wavelength box add cosines at $3k/4,5k/4$ with phases $0.4,1.2$ and one tenth the modulation amplitude each. Without symmetry breaking, merely repeating the initial data exactly would leave a shorter periodic solution.

Use $T=9$ through time 1850, then keep fixed or decrease linearly to 6.5 over 100 or 600 units and hold. These illustrate a crossing, not a reconstructed temperature history. The switch is near the first large crest. At amplitude 0.002 the sinusoidal ion bounce period $2\pi/\sqrt{k|E|}$ is about 9.9 ms at 9 kHz. A linear damping rate alone is therefore insufficient.

## Measurements

Measure $2|E_k|$ and $D=(2\sum_q|E_q|^2)^{1/2}$ with both signs in the sum. Take the first sample at or below $1/e$ times each signal's own switch value. The table uses the fine runs. Times are delays in plasma units, at sampling step ten. The low-band column gives the maximum analogous norm restricted to $0<|q|<k$ after switching.

| wavelengths | ramp | initial D | carrier delay | D delay | low band | final D |
|---|---|---|---|---|---|---|
| 1 | fixed | .002933 | >1700 | >1700 | 0 | .002886 |
| 1 | 100 | .002933 | 240 | 230 | 0 | .000818 |
| 1 | 600 | .002933 | 430 | 440 | 0 | .000648 |
| 4 | fixed | .002919 | >1700 | >1700 | .001856 | .003857 |
| 4 | 100 | .002919 | 240 | 230 | .000117 | .000854 |
| 4 | 600 | .002919 | 440 | 440 | .000126 | .000684 |

Divide by $2\pi\,9000$ to obtain seconds. The control develops subharmonics without fast total loss. In the ramp runs both diagnostics drop. At fixed density perturbation the instantaneous screening change alone multiplies the carrier by $(k^2+1.025/9)/(k^2+1.025/6.5)>0.72$, insufficient for the observed drop. Thus evolving ion density is essential. The residual field need not decay exponentially or monotonically.

Spatial Fourier drift (Nyquist removed) alternates with six-point semi-Lagrangian velocity kicks on $[-7,12)$ with zero extension. A half first kick puts subsequent density samples at integer times since a final half kick preserves density up to truncation. Double 16 points per wavelength and 768 velocity points while halving the 0.5 step. The total crossing times agree at both resolutions. The late low-band maximum in the four-wave control changes from .002434 to .001856, so use it qualitatively. Interpolation and velocity filamentation limit late-time accuracy. The mass check alone does not imply convergence.

## Independent scales and discrimination

The auxiliary code solves $k^2+\sum_j(n_j/T_j)(1+\xi_j Z(\xi_j))=0$, $\xi_j=(\omega/k-u_j)\sqrt{m_j/(2T_j)}$, with the Landau function implemented through the complex error function. For zero current use electron drift $0.025(5)/1.025$ with the same sign as the positive beam velocity. At the carrier the acoustic root changes from growth 0.001804 at 9 to damping 0.007025 at 6.5. At the hotter-beam Table 1-like state the code also finds damping. These are Maxwellian checks, distinct from both the evolved plateau and the separate illustrative 10-to-6.5 linear ramp in the script.

* Look for a resolved fall in integrated power **and** carrier power, correlated with passage of a measured distribution through marginality and a shift of phase speed. In a trapped state look also for a remnant or rebound. Estimate marginality using the actual beam, since its temperature and drift matter.
* Growth of subharmonics, spatial coarsening or oblique power while total power survives favors redistribution. A spectrometer following only the carrier could infer excessive decay. Four wavelengths are not a general exclusion of merger-driven loss.
* For a Gaussian coherent spectrum of standard deviation $\sigma_k$ linearize the Doppler-shifted frequency. Fourier integration gives a transit e-fold $\sqrt2/(\sigma_k|v_g-v_{\rm probe}|)$, with the analogous transverse term added in inverse time squared. In the core frame the auxiliary dispersion at 10 gives about 11 ms for $\sigma_k=k/100$ and a stationary probe. Test this by measuring bandwidth and propagation with separated receivers. A delayed copy of the same spatial envelope need not imply plasma-frame dissipation.

## Verification

Compile in the directory shown and run with NumPy and SciPy. The post.dat columns are wavelength count, spatial and velocity resolutions, step, ramp duration (zero means fixed), time, carrier, total, low band and mean density error. The comparison script separately checks the kinetic root residuals.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `g++ -O3 -std=c++17 post.cpp -o post && ./post > post.dat && python3 summary.py && python3 compare.py`.

## Sources

[Official statement for PC-6664](https://openrsi.foundation/openrsi-physics/commons/p/PC-006664/)

- [PSP waveform and packet duration, Fig. 4](https://arxiv.org/pdf/2108.07802)
- [Single-wavelength study, normalization and observational inputs](https://arxiv.org/pdf/2407.10541)

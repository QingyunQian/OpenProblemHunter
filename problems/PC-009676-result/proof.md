# Phase-averaged beam-reversal contrast in the light from a traveling-phonon lithium-niobate ring

Quantitative coupled-mode electrodynamics for the CL alternative with a specified aloof trajectory. Includes both output directions, converted frequencies, phase averaging, optical resolution and photon-count thresholds.

At 1561 nm, 8.533 GHz acoustic bias, 3.7 mW on chip, amplitude half-width 0.70 GHz and 0.50 GHz Gaussian optical resolution, the predicted reversal contrast magnitude is 0.557 before background. Halving the quality factor leaves 0.295. A filter in the photon arm can resolve this, whereas energy analysis of the electron would require microelectronvolt resolution.

## Geometry and drive

Use a split lithium-niobate racetrack with counterpropagating TE modes, a guided traveling acoustic wave phase matched to backward Brillouin scattering on one straight and a vacuum-exposed straight on the other. Take a 10 micrometre effective electron interaction length, 100 nm lateral gap, nonzero longitudinal evanescent field on the selected side and effective index 2 at 1561 nm. Use the same line in reverse without reversing the acoustic wave. Phase matching requires $`v=c/2`$ or about 79.1 keV. Only one straight is sampled. Reflection reversing the electron would reverse the traveling bias.

In Lorentz-work mode projection the moving current drives each traveling mode by an amplitude proportional to

```math
\int_{-L/2}^{L/2} E_\parallel^* e^{i(2\pi f/v_e\mp\beta)z}dz
```

where the constant envelope is used in this integral and $`v_e`$ is signed. Reversal interchanges the two magnitudes. At matching the unwanted power fraction is $`\epsilon=\operatorname{sinc}^2(\beta L)\le1/(\beta L)^2<0.00016`$. The source is effectively flat across tens of GHz since transit takes 67 fs. No external optical pump is required.

## Floquet scattering of the broadband source

In ordinary GHz units near the cavity let $`D(x)=k-ix`$ and $`o=8.533`$. Use the traveling coupling of Xu et al. Eq. 1. In the two-mode rotating-wave model the **entire** frequency network consists of disjoint blocks

```math
\begin{pmatrix}D(x)&ig e^{i\phi}\\ig e^{-i\phi}&D(x-o)\end{pmatrix}
\binom{a_+(x)}{a_-(x-o)}=\binom{s_+(x)}{s_-(x-o)}.
```

Each conversion reverses propagation. The next must undo the frequency shift. Thus higher translated orders vanish in this model rather than being dropped after a first-order expansion. Require other optical lines far from the translated pair and small static backscattering. The calibrated coupling in GHz satisfies $`g^2=1.774 P`$ for acoustic power $`P`$ in mW. At 3.7 mW this gives 2.56 GHz, a mode-coupling depth $`g/f_0`$ about $`1.33\times10^{-5}`$. For a unit-overlap traveling sinusoidal relative permittivity modulation the corresponding peak depth would be $`4g/f_0`$ by first-order frequency perturbation and the traveling Fourier coefficient. The measured coupling avoids assuming a material overlap.

Average over uniform arrival phase. Cross terms between unconverted and converted source amplitudes vanish. Sum equal-throughput output intensities in the two bus directions at the **same detected frequency**. For unit forward launch this gives, up to a constant,

```math
S(x)=\frac{|D(x-o)|^2}{|D(x)D(x-o)+g^2|^2}
+\frac{g^2}{|D(x)D(x+o)+g^2|^2}.
```

For reverse launch use $`S(-x)`$. Including leakage gives $`S(x)+\epsilon S(-x)`$ and its mirror. Hence contrast scales by $`(1-\epsilon)/(1+\epsilon)`$. Integrated contrast vanishes. A spectrally unresolved photon counter misses the effect.

## Optical resolution and controls

Use the positive offset $`d=(\sqrt{o^2+4g^2}-o)/2`$ (about 0.71 GHz at 3.7 mW), convolve with an intensity Gaussian of FWHM $`W`$, and difference opposite launches divided by their sum. For $`k=0.70`$ GHz ($`Q=f_0/(2k)\simeq1.37\times10^5`$), the magnitudes at $`W=0.5,1,2,5`$ GHz are 0.557, 0.482, 0.292 and 0.079. At 0.5 GHz resolution and the same width, lowering power to 1 and 0.5 mW gives 0.108 and 0.030. The photon filter specification lists 35–500 MHz bandwidth options and 250 MHz tuning increments near 1550 nm. Specify the center close to the desired offset, measure the actual filter function and track the common center with a separate reference. A 0.5 GHz channel corresponds to 4.1 pm or 2.07 microelectronvolts.

For independent Poisson records with equal exposures, expected difference over shot noise is $`|A|\sqrt{N_s/(1+B/N_s)}`$ for contrast $`A`$, summed signal $`N_s`$ and symmetric background $`B`$. At 0.557 and equal signal and background, 162 signal counts suffice for nominal five-sigma mean separation at a preselected offset, neglecting calibration noise. Check the opposite offset, acoustic reversal and zero-power null. A fixed port imbalance must not be interpreted as CL asymmetry.

## Context and sources

I combine the reversal question of Yu et al., measured acousto-optic coupling from Xu et al. arXiv:2509.01940, the electron–ring coupling geometry exemplified by arXiv:2202.12821 and the linked TFN filter specifications. My calculation is for spontaneous beam-driven photon spectra rather than optical transmission. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9676) · [arXiv 2106.08804](https://arxiv.org/abs/2106.08804) · [arXiv 2509.01940](https://arxiv.org/abs/2509.01940) · [arXiv 2202.12821](https://arxiv.org/abs/2202.12821) · [Source 4](https://www.indie.inc/wp-content/uploads/2024/12/MKT-FTECH-TFN-Data-sheet-TFN-4.4_En.pdf)

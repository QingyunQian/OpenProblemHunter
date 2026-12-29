# Width and drive tests of the Sr₂RuO₄ shear anomaly

## What the observations distinguish

For the stated numbers the ratio is $17.5/(2\times0.2)=43.75$. At continuous density, the factor of two follows by differentiating $c_{66}=\rho v^2$. Use magnitudes in modulus ppm throughout. Under the reported same-sample control the large discrepancy travels with the change of sample or its particular measurement conditions. A universal frequency response cannot produce it. A critical relaxation term can contribute to the temperature width. The usual change in transition temperature during the sound cycle is too small by orders of magnitude. A unique allocation between specimen dependence, a setup response and an additional nonlinear material response is unidentifiable. Here are quantitative tests of those statements.

## 1. Reconstruct the pulse-echo anomaly before using a jump ratio

I extracted all 129 blue diamond centers of Fig. 2b in Benhabib et al. from the vector paths. The ordinate is already the difference from an in-plane-field reference. On the source plot coordinates $T=(x-500)/690$ in K and $\Delta v/v=(1987-y)/3255$ in ppm from the ticks. Multiplying by two gives these direct checks.

| interval (K) | points | mean modulus difference (ppm) | within-interval SD (ppm) |
|---|---:|---:|---:|
| below 0.90 | 74 | −0.414 | 0.014 |
| 0.90 to 1.35 | 26 | −0.432 | 0.027 |
| above 1.51 | 10 | +0.008 | 0.018 |

This is a small anomaly extending well below the transition. It is not just a first point in a narrow interval at onset. To quantify the width without prescribing a relaxation rate, fit $C-A\Phi((T_m-T)/w)$, with $\Phi$ the standard normal CDF. The 10–90% width is $2\Phi^{-1}(0.9)w$. The all-point fit gives $A=0.440$ ppm, $T_m=1.4131$ K, width 67.2 mK, RMS residual 0.0212 ppm. With lower cutoffs 1.0 and 1.25 K, and with or without a common linear background, the widths span 67–76 mK and amplitudes 0.439–0.468 ppm. These are unweighted descriptive fits to plotted differences. The many displayed digits in the CSV are for reproducibility only. No independent-error assumption or sub-mK accuracy is implied.

Ghosh et al. instead extrapolate two fitted branches through the 1.38–1.43 K transition assignment interval and average their separation. Their 50 mK interval is not a measured 10–90% width. Replacing 0.4 by the fitted 0.440 still gives about 40. The distinction between a branch separation and the initial response close to onset is important.

## 2. Frequency test including critical slowing down

For a single relaxational contribution with static magnitude $A$, storage anomaly $D$ and loss magnitude $L$,
\[
 D=A/(1+\omega^2\tau^2),\quad L=D\omega\tau,\qquad \omega=2\pi f.
\]
Writing $r=D_l/D_h$ for 2.5 and 169 MHz gives
\[
 \tau^2=(r-1)/(\omega_h^2-r\omega_l^2).
\]
The fit to the two quoted numbers yields $\tau=6.187$ ns and $A=17.665$ ppm. It predicts losses 1.70 and 2.63 ppm, and a 3 GHz storage anomaly of only **0.00130 ppm**. The related estimate in Ghosh et al. used a rounded ratio of 50. Two unconstrained parameters for two amplitudes do not test this mechanism.

For the proposed critical $\tau=\gamma/x$, $x=T_c-T>0$, the normalized storage step is
\[
 F=x^2/(x^2+w_f^2),\quad w_f=2\pi f\gamma .
\]
It is zero above onset. The half-height undercooling is $w_f$, the 10–90% width $8w_f/3$, and the low-temperature extrapolated plateau in this model is the full $A$. At equal undercooling the 43.75 ratio requires $w_h/x=\omega_h\tau=6.57$ to the shown precision. At only 25 mK undercooling the required high-frequency width is already **438 mK**. At 100 mK it is **1.75 K**. Equivalently a 0.10 K critical width would permit that suppression only about 5.7 mK below onset.

Test the shape directly with $C-AF$. Here $T_c$ is onset, different from the midpoint $T_m$. The last column fixes the plateau to the RUS value while allowing a new width and onset.

| data used | free $A$ (ppm) | width (mK) | free RMS (ppm) | RMS at 17.5 ppm |
|---|---:|---:|---:|---:|
| all | 0.438 | 75.9 | 0.0218 | 0.161 |
| $T>1.0$ K | 0.477 | 107.0 | 0.0218 | 0.151 |
| $T>1.25$ K | 0.477 | 107.8 | 0.0202 | 0.0859 |

The checks allow $T_c$ between 1.36 and 1.53 K, $|C|\le0.15$ ppm, $0.1$ mK $\le w_f\le12$ K and, in the sensitivity runs, an added common slope up to 0.5 ppm/K in magnitude. Even with that slope the constrained RMS is 0.0824 ppm for the near-transition cut. Some constrained fits run to the parameter bounds. Their extreme widths should not be interpreted as estimates of physical parameters. The near-transition cut avoids assuming that critical dynamics remains valid to zero temperature. Intrinsic widths inferred from the free pulse-echo fits alone would correspond to just 1.1–1.6 mK at 2.5 MHz. Sample inhomogeneity and thermal resolution can broaden the observed transition. The problem for a common critical response is the missing **amplitude**, even where the observed pulse-echo signal has flattened.

## 3. Driving strain in the correct symmetry channel

For a reversible instantaneous tangent stiffness $g(T,\epsilon)$, let $\epsilon=e\cos\theta$. Integrating the in-phase fundamental of the stress by parts gives
\[
 g_1=\frac{1}{\pi e}\int_0^{2\pi}\sigma(T,e\cos\theta)\cos\theta\,d\theta
 =\frac1\pi\int_0^{2\pi}g(T,e\cos\theta)\sin^2\theta\,d\theta.
\]
Thus strain modulation of a transition gives a positive normalized average. For a linear shift $s\epsilon$ the distribution of shifts has density $2\sqrt{1-z^2}/\pi$ in units of $|s|e$, $|z|\le1$. Even a cusp with both one-sided slopes bounded by $|s|$ has a total shift range at most $2|s|e$. Away from that range both plateaux are unchanged. The same support bound applies to the additional quantile displacement of an already broadened monotone step if each local curve is simply shifted.

Mattoni et al. report a direct $B_{2g}$ slope limit of about 6 mK/% for $\epsilon_{xy}$, with a quadratic derivative bound of order 60 mK/%². Taking their quoted typical drive estimates literally in **percent**, the upper bounds on linear broadening are 0.00012 μK at $10^{-8}$% (RUS) and 0.012–1.2 μK at $10^{-6}$–$10^{-4}$% (echo). The quadratic shift at the largest drive is at most 0.0003 μK. Even a factor of two shear convention or a slope as large as the ultrasound-inferred 750 mK/% gives a width far below the observed scale. This test concerns quasistatic transition modulation. The quoted drives are not calibrated strain sweeps on those two specimens. Dissipative heating, nonlinear domain dynamics and saturation of an internal response are different hypotheses.

## 4. Separate the part attributable to frequency from what remains

Ramshaw's review reports that pulse echo on the **RUS specimen** gives the RUS-sized anomaly up to 3 GHz. The underlying Shragai–Ramshaw measurement is identified as unpublished. No raw uncertainties or drive sweep for that control are supplied. Consequently the following inference is conditional on the reported matching of jumps and comparable extraction.

Even a distribution of ordinary relaxations with positive weights cannot repair the fixed-time fit. For matched windows with nonnegative averaging weights, a common response
\[
 D(f)=D_\infty+\int\frac{d\mu(t)}{1+(2\pi f t)^2},\qquad d\mu\ge0
\]
is nonincreasing. If the 3 GHz control is within a fraction $\delta$ of the low-frequency value on that sample, frequency alone can account for at most $17.5\delta$ ppm of the 17.1 ppm difference. At least $17.1-17.5\delta$ ppm must enter elsewhere. To explain all of it would require $\delta\ge0.9771$. A signed extrapolation operator need not preserve monotonicity. A change in that operator would itself be a measurement-condition explanation. No numerical uncertainty is assigned to the unpublished control here.

One can see precisely why the residual cannot be uniquely assigned. Write the fitted height after correcting for any specified dispersion as $A_s M_{s,j}D_s(e)$ with intrinsic sample amplitude, response of a particular setup and extraction, and drive response, respectively. At negligible dispersion the two observations are matched equally by a relative intrinsic amplitude 0.02286 with unit response, or by a relative measurement factor 0.02286 with the same intrinsic amplitude. A jump proportional to squared coupling at fixed other coefficients would require a coupling ratio 0.151. A hypothetical drive suppression $D_s(e)=1/[1+(e/e_*)^2]$ would need $e_*\simeq0.153e_{\rm echo}$ for a negligible RUS drive, and would have to respect the additional same-sample control. These give independent quantitative tests. They are not evidence for any one of these alternatives.

The supported conclusion is a specimen- or measurement-specific amplitude difference, conditional on the same-sample report, with possible ordinary rounding in temperature. The common critical relaxation proposed for the discrepancy fails the pulse-echo shape test even independently of that report. Resolving the remaining degeneracy would require a crossover comparison of both samples and setups at matched calibrated drive, including the loss quadrature and the same branch-extraction rule. Identifying one microscopic cause from the two published heights and widths alone would be an underdetermined inverse problem.

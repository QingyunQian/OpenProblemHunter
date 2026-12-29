# Opposite brightness changes during the same evaporative cooling episode

## The quantity to attribute

Fix a line of sight, pixel, geometrical depth and time interval. Assume the optically thin low-density equilibrium law in the question, fixed composition and a known differentiable band response $R$. Define the contributions by the actual time history in fixed cells:
\[
 D=\int dt\int ds\,2 n R(T)\partial_t n,\qquad
 H=\int dt\int ds\, n^2 R'(T)\partial_t T .
\]
The measured change is exactly $D+H$ by the product rule. This convention allows both terms to act throughout the interval. It avoids assigning the finite cross term entirely to whichever variable happens to be updated last. It measures density and temperature contributions to emitted power. The same conduction can drive both, so this is not an assignment of independent causes of heating. Variable filling fraction, moving boundaries or time-dependent abundances would need additional terms.

For a resolved uniform strand of constant path length write $a=\dot n/n$, $b=-\dot T/T$, $\chi=d\log R/d\log T$. Then
\[
 (\dot D,\dot H)=I(2a,-\chi b).
\]
During simultaneous evaporation and cooling ($a,b>0$), if $\chi>0$ the strand brightens exactly for $\chi b/(2a)<1$, and fades for the reverse inequality. If $\chi<0$ both contributions brighten it and the larger magnitude is determined by $|\chi|b/(2a)$. For a mixed pixel integrate these **signed** local rates weighted by emissivity before comparing. Comparing two hydrodynamic times alone misses the factor of two and the band slope.

## Chosen instrument and physical model

Use two calibrated, continuum-only, flat energy-flux windows $[E,E+w]$ with $E=0.7,3.0$ keV and $w=0.1$ keV. Assume thermal free-free emission with constant Gaunt factor and resolved line contamination removed. These are explicit ideal imaging passbands. They need no assumed AIA temperature calibration. Integrating the emissivity $T^{-1/2}\exp[-E/(k_BT)]$ gives, up to a known factor,
\[
 R_E(T)=T^{1/2}e^{-E/(k_BT)}(1-e^{-z}),\quad
 z=w/(k_BT),\qquad
 \chi_E=\tfrac12+E/(k_BT)-z/(\exp z-1).
\]
For a single isothermal component after subtraction of stationary foregrounds the two intensities themselves suffice. In common calibrated units
\[
 T=\frac{E_h-E_l}{k_B\log(I_l/I_h)},\quad
 \frac{n(t)}{n(0)}
 =\left[\frac{I_l(t)R_l(T(0))}{I_l(0)R_l(T(t))}\right]^{1/2}.
\]
Thus one can integrate $2I\,d\log n$ and $\chi I\,d\log T$ directly, without knowing the common path length. The fractional temperature error to first order is the fractional band-ratio error divided by $|\log(I_l/I_h)|$. Accurate recovery needs adequate high-band counts and sampling of the thermal trajectory.

For a fully specified forward experiment take one symmetric closed strand, half-length $L=4\times10^9$ cm, in a zero-dimensional enthalpy model. A short heat pulse ends at time zero with the parameters below. We analyze the interval from the hot post-pulse state down to $0.8T_0$, before draining. Use electron density $n$, fully ionized hydrogen thermodynamics and equal electron and ion temperatures. In cgs units take
\[
 C=\frac{2\kappa_0 T^{7/2}}{7L^2},\quad
 \kappa_0=9.2\times10^{-7},\qquad
 P=n^2\,10^{-22}(T/10^7\,{\rm K})^{-1/2}.
\]
Here $C$ is the adopted downward conductive power per volume and $P$ a specified effective coronal radiative loss including other wavelengths. The first formula estimates the gradient of $T^{7/2}$ over a half-length. Let fraction $\eta$ of the delivered flux return as upward enthalpy of evaporating plasma, the rest being lost below. Since one electron-proton pair carries enthalpy $5k_BT$, continuity and energy balance are
\[
 \dot n=\eta C/(5k_BT),\qquad
 3 k_B\,d(nT)/dt=-(1-\eta)C-P.
\]
This reduced model neglects kinetic and gravitational energy, uses a prescribed return efficiency and has no further heating. It is an explicit test case motivated by enthalpy models. In particular one must subtract the returned enthalpy from the conductive energy loss. Otherwise evaporation is charged twice.

The loading and nominal conduction times have ratio
\[
 \tau_n/\tau_{\rm cond}=(5nk_BT/(\eta C))/(3nk_BT/C)=5/(3\eta).
\]
The actual temperature decline obeys
\[
 b/a=1+\frac{5}{3\eta}\big(1-\eta+P/C\big).
\]
The two times are comparable throughout the examples. The upflow speed inferred from continuity is $La$, with peak Mach number below 0.104 in the tests, supporting the neglect of bulk kinetic energy.

## Quantitative answers

The verifier evolves $\log n,\log T$ and both contributions normalized by the respective **initial band intensity**, stopping at the specified temperature. The first state has $n_0=5\times10^9\ {\rm cm}^{-3}$, $T_0=10$ MK and $\eta=0.90$. Its initial loading, nominal conduction and actual temperature times are 738, 399 and 579 s. Over 176.6 s the density rises by 17.86%. The additional states test changes in loading efficiency and initial conditions.

| Initial density in $10^9$ cm$^{-3}$, temperature in MK, $\eta$ | Band (keV) | Density $D/I_0$ | Temperature $H/I_0$ | Total $\Delta I/I_0$ |
|---|---|---:|---:|---:|
| 5, 10, 0.90 | 0.7–0.8 | +0.37023 | −0.12040 | +0.24983 |
| same | 3.0–3.1 | +0.27240 | −0.63110 | −0.35870 |
| 7, 11.5, 0.85 | 0.7–0.8 | +0.33559 | −0.08814 | +0.24745 |
| same | 3.0–3.1 | +0.25656 | −0.55827 | −0.30171 |
| 6, 10.5, 0.95 | 0.7–0.8 | +0.39777 | −0.11060 | +0.28717 |
| same | 3.0–3.1 | +0.29678 | −0.61500 | −0.31821 |

The instantaneous comparison also has a fixed sign here. Since $P/C$ grows as $n^2 T^{-4}$ and $\chi_E$ increases as $T$ falls, the positive ratio $\chi_E b/(2a)$ is increasing. It stays below 0.44 in the soft band and above 1.70 in the hard band over the examples. Thus the same evaporation dominates soft brightening and only partially compensates the temperature-driven hard fading. Independently inverting the two synthetic intensities at 501 sample times recovers both thermal variables within relative error $10^{-12}$, and the normalized budget residual is below $10^{-8}$.

## What mixed observations can establish

Even perfect spectral measurements cannot in general apportion the terms in a spatially unresolved changing mixture. On a periodic depth label $s\in[0,2\pi]$ take $n^2=2+\cos(s-\omega t)$ and choose $T$ on a monotone response branch so that $R(T)=R_0+c\sin(s-\omega t)$ with $c$ small. Translation leaves the integral in **every** passband unchanged. Yet in the selected band the density and temperature rates are $+\pi\omega c$ and $-\pi\omega c$. A static copy has both rates zero. Adding the same varying component to the two cases gives nonconstant indistinguishable light curves. This is a kinematic nonuniqueness of the observation operator, independent of the strand example. For a known multistrand trajectory the first two integrals still give the exact decomposition. For unrestricted unresolved observations additional spatial information or a dynamical model is essential. No dominance claim is made for a particular observed flare without that information.

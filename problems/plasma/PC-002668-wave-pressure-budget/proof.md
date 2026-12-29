# Wave pressure leaves a heating shortfall between 14 and 203 solar radii

## Result

For the radial means of the Parker Solar Probe and Solar Orbiter sample, my flux-drop estimate is about **0.10 keV per proton–electron pair** after subtracting pressure work. The inferred net nonadiabatic heating is **0.17 keV**. Thus the dissipation is substantial but supplies only about **60%** in the mean outward-wave model. An independent closure using the magnetic or velocity profiles separately gives about 0.107 or 0.103 keV. The statement concerns this statistical tube and the sampled fluctuation band, with the caveats below.

## Measurements and conventions

Use the published profiles of the joint PSP/Solar Orbiter budget study, Figs. 1–4 and their captions. Write $x=r/(14R_\odot)$ and $X=203/14$. The speed fit is $V=60\ln(r/R_\odot)+121$ km/s, giving 279 to 440 km/s. Use $n=n_0 x^{-N}$, $N=2.15$, and fit shapes
$$
 T_p=T_{p0}x^{-0.60},\quad T_e=T_{e0}x^{-0.61},
 \quad b=b_0x^{-0.53},\quad v=v_0 x^{-0.58}.
$$
Here $b=\delta B/\sqrt{\mu_0\rho}$, $v=\delta v$ and $\rho=m_p n$. The normalizations are approximate readings of the **mean** curves near the inner edge, combined with the reported exponents. The red curves and the dashed regression lines need not coincide exactly.

| Input | Approximation | Source |
|---|---:|---|
| $n_0$ | 3400 cm$^{-3}$ | Fig. 1b |
| $T_{p0},T_{e0}$ | 0.60, 0.61 MK | Fig. 1c,d |
| $v_0,b_0$ | 98, 104 km/s | Fig. 2 |
| $\Phi_B,\Phi_m$ | $6.0\,10^{13}$ T m$^2$, $1.33\,10^8$ kg/s | Fig. 3 corrected levels, per unit angular normalization |
| Wave contribution $E_{w2}$ | 270 to 7 eV per pair | Fig. 4 cyan line, both axis scales |

**Unit check.** The numerical magnetic-flux scale in Fig. 3 is consistent with T m$^2$ for $B_R r^2$. The printed nT m$^2$ label interpreted literally gives a field smaller by $10^9$. The stated interpretation gives about 2.68 nT at 1 au and $V_A$ comparable to $V$ at the inner boundary. The mass-flux axis is in kg/s so it includes the particle mass. The main flux-drop-minus-work estimate below is independent of this magnetic-flux unit interpretation. Its effect enters the wave-action comparison and the separate amplitude closures.

## Conserving reference and the work term

Assume a stationary one-dimensional tube with nearly constant $\Phi_m=\rho VA$ and $\Phi_B=|B_R|A$ as found after the published expansion correction. For radial propagation use the radial Alfvén speed. Then
$$
 y=V_A/V=(\Phi_B/\Phi_m)\sqrt{\rho/\mu_0}=y_0x^{-N/2}.
$$
This recovers $y=0.960$ to $0.054$, or $V_A=268$ to 24 km/s. The acceleration is included in constructing the local $V_A$ and area $A=\Phi_m/(\rho V)$. It cancels explicitly from the ratio at fixed mass and magnetic flux.

For outward Alfvén waves with equal kinetic and magnetic energies put $U=b^2=v^2$. The wave pressure is $P_w=\rho U/2$. Advection of energy plus pressure and propagation relative to the plasma give the specific wave energy flux
$$
 e=\frac{A[(\rho U+P_w)V+\rho U V_A]}{\Phi_m}
   =(3/2+y)U .
$$
The power transferred to bulk motion is $\int AV(-dP_w/dr)\,dr$. Per unit transported mass this gives
$$
 W=-\int_1^X\frac{dP_w}{\rho}
 =\frac{U(1)-U(X)}2+\frac N2\int_1^X U\,d\log x.
$$
The residual heating is $Q=e(1)-e(X)-W$. The sign follows from a decreasing pressure doing positive work. In differential form
$$
 dQ=-(1+y)dU+\tfrac12(1-y)U\,d\log\rho
     =-(1+y)U\,d\log\!\left[U(1+y)^2/y\right].
$$
The bracket equals the specified wave action divided by mass flux. Its constancy gives the nondissipative amplitude ratio
$$
 \sqrt{U(X)/U(1)}
 =\frac{1+y_0}{1+y(X)}\sqrt{\frac{y(X)}{y_0}}=0.442 .
$$
The fitted magnetic and velocity ratios are only 0.242 and 0.212. This difference survives the pressure-work correction. The verifier checks the integrated conserving solution by quadrature to better than $10^{-9}$ eV per pair.

## Evaluation and tests

Multiply specific energies in (km/s)$^2$ by $10^6m_p/e_{\rm charge}$ to get eV per pair. For an rms power-law amplitude $b=b_0 x^{-s}$,
$$
 W=\frac{N+2s}{4s} b_0^2(1-X^{-2s}).
$$
This is about 161 eV with the measured magnetic profile. Using the observed $E_{w2}$ difference of about 263 eV gives **102 eV** after work. Using $(3/2+y)b^2$ at both ends instead gives **107 eV** after work. Using the velocity amplitude throughout the equipartition closure gives **103 eV**. The source's flux uses additional observational information, so these estimates need not coincide.

For an independent check allowing unequal transverse amplitudes, the quadratic ideal-MHD flux per unit mass flux is $v^2/2+b^2+y Cvb$ where $C$ is the outward signed normalized covariance. This follows by adding the kinetic term to the advected magnetic energy and magnetic tension term. Even maximizing the inner value with $C=1$ and minimizing the outer with $C=-1$ gives a drop of 257 eV and a residual of 96 eV for the two fitted amplitudes. This last calculation assumes transverse fluctuations and uses squared fitted mean amplitudes. Averages of products, nontransverse terms and fitted normalizations explain why it cannot be imposed as an exact bound on the plotted flux of the full sample.

For each isotropic monatomic population with $T=T_0x^{-c}$ the first law per particle gives
$$
 H=\int(\tfrac32 k_B\,dT-k_BT\,d\log n)
 = k_BT_0 \frac{N-3c/2}{c}(1-X^{-c}).
$$
This vanishes at the adiabatic exponent and uses the polytropic index $1+c/N$ near 1.28 here. The protons require about 86 eV and the electrons 86 eV. Closing their combined 172 eV would require a wave-flux drop near **333 eV** at the same measured pressure work, or $b_0$ near **132 km/s** if both wave flux and work are recomputed under the magnetic closure.

The code scans all corners of a sensitivity box using $N=2.15\pm0.02,\ s=0.53\pm0.02,\ c_p=0.60\pm0.03,\ c_e=0.61\pm0.01$, $b_0=104\pm5$ km/s, each inner temperature varied by 0.04 MK and $y_0$ from 0.85 to 1.07. The last four ranges are deliberate reading and closure tests. At these corners, work is 142–181 eV and heat demand 151–194 eV. Increasing the measured drop by 15 eV still gives a largest sampled fraction 0.899. The magnetic closure gives at most 0.902 on the same grid. These are sensitivity checks, with no joint statistical coverage attributed to them.

The electron temperature over the Solar Orbiter part is reconstructed in the original study. Here $H$ is **net** heating relative to adiabatic expansion. A heat-flux divergence, particle exchange, inward waves, turbulent transport across the tube, or a difference between the square of a fitted mean amplitude and a mean square can change attribution to local dissipation. The calculation resolves the stated outward-wave budget of the published mean profiles. It does not claim a population-independent calorimetric measurement.

# Where does a conservative wall stop explaining escape?

This is a quantitative control for the mechanism question. [The experimental supplement](https://arxiv.org/abs/2112.12787) reports the onset around 25 nm, transverse momentum about 3 inverse micrometres, a 3.7(1) micrometre shoulder and a focused spot of about 5 micrometres FWHM. An onset and a persistent high-wall cutoff impose different tests.

## Scattering model

Model a straight portion away from corners by a Gaussian height $D(x)=H\exp[-x^2/(2s^2)]$. The 10–90 width fixes $s=3.7/(\sqrt{2\ln10}-\sqrt{2\ln(10/9)})$ micrometres, consistent with the spot width. Use a single longitudinal mode, no polarization loss and adiabatic longitudinal quantization. Tangential wave number is conserved. With $k$ the **normal** wave number in inverse micrometres the equation is
$$
u''+(k^2-U)u=0,\quad
U=(7\pi/D_0)^2[(1-10^{-3}D/D_0)^{-2}-1].
$$
$D$ is measured in nm and $D_0$ in micrometres. This follows from subtracting the exterior squared longitudinal wave number at fixed total frequency. It retains the full local squared-wave-number dependence, but omits transverse-mode couplings. To keep the calibration identical to the measured moderate-height law, match its linearization to Eq. S1 at $q=7$, $m=7.8\,10^{-36}$ kg, $k_BT$ per 17 nm with $T=300$ K. This gives $U_{\rm lin}=0.341765D$ and effective $D_0=1.41449$. The latter is a matched optical parameter, not a direct gap measurement. The linear barrier-top estimate for $k=3$ is already $9/0.341765=26.3$ nm.

For each constant slice of thickness $h$ form $p^2=k^2-U$. Back propagation of $(u,u')$ uses rows $(\cos ph,-\sin(ph)/p)$ and $(p\sin ph,\cos ph)$. Starting at the right with $(1,ik)$ gives incident amplitude $(u+u'/ik)/2$ at the left. Its inverse squared modulus is the transmitted flux fraction. The calculation imposes outgoing propagation beyond the ridge, rather than an infinitely thick step.

## Results

|Height nm|normal $k$ at 50% transmission|transmission at 3|linearized transmission at 3|
|---|---|---|---|
|20|2.639|0.9991|0.9996|
|25|2.959|0.688|0.828|
|30|3.251|0.00847|0.0210|
|35|3.521|0.0000560|0.000163|
|45|4.016|$7.38\,10^{-9}$|$2.96\,10^{-8}$|
|60|4.676|$7.25\,10^{-14}$|$4.98\,10^{-13}$|

At 35 nm, varying the rise across 3.6–3.8 micrometres gives $4.28$ to $7.32$ times $10^{-5}$. The mesh check halves the slice thickness from 10 to 5 nm. Relative transmission changes at $k=3$ stay below $2\cdot10^{-5}$ at the sampled heights. The truncation is at 14 micrometres on either side, beyond six fitted standard deviations. Direct flux balance is checked on every propagation.

Use the reported roughly 50 ps absorption time as a comparison interval, not a total residence time. With speed $\hbar k/m$ a normally incident ray in the smallest 20 micrometre box makes about 101 wall traversals of the box in that time. Even allowing 103 incoherent attempts, a union bound at 35 nm gives below 0.006 escape probability at the central width and below 0.008 across the two width extremes. At 45 nm it is below $1.3\cdot10^{-6}$ across the two extremes. The assumption here is a succession of traveling-wave encounters, not a coherent standing-wave decay calculation.

Thus ordinary traversal can explain the **scale of onset** at 25 nm. It predicts a rapidly moving transmission threshold. A cutoff that stays near 3 even at 35–45 nm cannot be explained by this calibrated conservative wall on the stated time scale. The difference suggests a test: measure the escape probability per normal encounter separately from the polarization-resolved missing power as the height increases. Simple transmission must track the threshold above and conserve flux. Missing power would motivate coupling to other longitudinal orders or scattering at the deformed stack. The [later structural study](https://arxiv.org/abs/2211.05096) is relevant to those alternatives. Neither the Gaussian profile at the largest heights nor a new dissipative mechanism is established here.

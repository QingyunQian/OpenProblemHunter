# Phenomenological neutral entropy excess in a silicon mass estimator

The mass 1.99 refers to the cold zero-field slope. A 0.65 K half-shell with zero net weight is narrow compared with roughly 3.5 K spacing at 1 T. The review estimates first-harmonic masses near 1.0–1.25 over 0.7–1.5 T. The assumed neutral density is about 9.6 × 10¹¹ cm⁻² with twelve adjusted parameters. At 2.5 K and density 2.3 in units of 10¹¹ cm⁻² the model gives about 1.9 versus 1.2. At 15.2 K and densities 4–6 it gives about 1.0 versus 1.4–1.9. These discrepancies preclude a quantitative interpretation.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9991#issuecomment-8116335227) reports the finite-field estimate and off-peak comparison against [the oscillation regime](https://arxiv.org/abs/cond-mat/0105081) and the cited entropy data.

I address the interacting-model option. The size and ordering in [Sec. 8.4, Fig. 47](https://arxiv.org/abs/2611.08677) can arise from the derivative of **neutral excitation energies** with respect to electron density. The inversion is especially sensitive to these modes. This is a constructive thermodynamic alternative. It does not establish the presence of those modes in the [measured devices](https://arxiv.org/abs/1511.05419).

## What the inversion measures

Use density $x=n/n_0$ with $n_0=10^{11}$ cm$^{-2}$, temperatures and energies in kelvin and entropy per area in $k_B n_0$. Two spins and two valleys give $C=2\pi\hbar^2n_0/(4m_b k_B)\simeq7.31$ K, $m_b=0.19m_e$. The constant-DOS chemical potential for mass ratio $m$ is $T\log[\exp(Cx/mT)-1]$. Its negative temperature derivative at fixed mass is
\[
 f(y)=y/(e^y-1)-\log(1-e^{-y}),\qquad y=Cx/(mT).
\]
The experimental-style inversion solves $f(y)=S_x$. Its logarithmic gain is
$\partial_{\log m} f=[y/(2\sinh(y/2))]^2\le1$. An added entropy derivative of one can increase the inferred mass by at least a factor $e$, holding $x,T$ fixed. The usual linear low-temperature quasiparticle entropy instead gives $S_x\simeq(\pi^2 T/3C) M_F'(x)$ for a smooth liquid. A growing Fermi mass upon depletion contributes with the **wrong sign** there. Merely inserting that mass into the fixed-mass formula is not thermodynamics.

## An extensive model

Take a density-dependent Landau spectrum, plus independent neutral two-level excitations whose energies couple to the spatially averaged electronic density. Explicitly in each number sector the Hamiltonian is the sum of occupied band energies, $\sum_{j,l}\Delta_j(\hat N/(n_0\mathcal A))\,p_{jl}$ for projectors $p_{jl}=0,1$, and an optional temperature-independent charging energy $\mathcal A n_0 K x^2/2$, with area $\mathcal A$. This is a mean-field density interaction. Neutral modes can represent nonmagnetic configurations, not independent unscreened spin moments. They carry no electron number. All parameters are independent of temperature.

Use a radial monotone band per spin and valley, defined by its total DOS
\[
 g_x(E)=C^{-1}\left[1+(M_F-1)(1-2|v|){\bf1}_{|v|\le1}\right],\quad
 v=(E-Cx)/w,\quad E\ge0 .
\]
Here $w=0.65$ K on the tabulated range and
$M_F=1+0.995\cos^2(\pi t/2)/(1+(x/1.75)^{10})$,
$t=\mathrm{clip}((x-2.4)/0.9,0,1)$. Each half-shell has zero integrated DOS correction and the DOS stays positive. Inverting its cumulative state count specifies the dispersion. The Fermi energy is $Cx$ and the orbit-area derivative gives cyclotron mass $M_F m_b$ as $T,B\to0$. This is a bounded enhancement of the order seen around the peak, not a fit to the divergent low-density extrapolation. The narrow shell is a control separating two energy windows.

Define $Y=x$ above 0.35, and $Y=2x^2/0.35-x^3/0.35^2$ below. Set
\[
 z_j=(Y-b_j)/w_j,\quad \Delta_j=D_j\exp[-0.42\,\mathrm{erf}(z_j)],
 \qquad N_j/(\mathcal A n_0)=A_jw_j\sqrt\pi/0.84 .
\]
Use the following parameters in the order $(D_j,A_j,b_j,w_j)$:
$(3,4.86,1.035,0.567)$, $(12,1.19,1.54,0.67)$, $(26,1.07,2.52,0.94)$.
The gap decrease describes screening of a local energy splitting. The model has positive heat capacity at fixed density and vanishing low-temperature entropy. A sufficiently large $K$ can make the total compressibility positive on compact smooth portions of the stated density and temperature range without affecting this test.

Let $P(E)=(1+\exp[(E-\mu_0)/T])^{-1}$, with $\int g_xP=x$, and $h(p)=-p\log p-(1-p)\log(1-p)$. Differentiating the entropy at fixed $T$ gives
\[
 S_x=\partial_x\int g_x(E)h(P(E))\,dE+
 Y'\sum_j A_j e^{-z_j^2}
 \left[\frac{\Delta_j/T}{2\cosh(\Delta_j/2T)}\right]^2 .
\]
The last term follows from $\partial_{\log\Delta}S_{\rm two\ level}=-C_{\rm two\ level}$ per mode. $\mu_0$ is the occupancy multiplier, not the thermodynamic chemical potential. The latter contains the derivatives of the spectrum and the neutral couplings. Using $S_x$ keeps all rearrangement terms.

## Quantitative test and limits

The three scales are phenomenological. I used rough guides to the shape of the curves in Fig. 47, initially minimizing deviations in entropy-derivative space with a broad constant DOS, then rounding and adjusting the parameters and adding the narrow-shell control. This is calibration, not a blind fit or raw experimental data. The [program](verify.py) integrates the DOS correction at fixed particle number. To avoid cancellation it computes the bare entropy difference for two occupancy multipliers by integrating $h(P(0))/C$ in the multiplier. It halves the derivative step while doubling quadrature order. [Tables](trace/check.txt) give all 81 density-temperature points.

| $T$ (K) | $S_x$ at $x=1$ | inferred $m$ at $x=1$ | largest $m$ on the nine-density grid |
|---|---|---|---|
|2.4|1.592|5.43|5.43|
|2.5|1.549|4.99|4.99|
|2.8|1.446|4.01|4.01|
|3.5|1.332|2.85|2.85|
|4.8|1.348|2.11|2.22|
|7|1.507|1.71|1.90|
|10|1.699|1.46|1.72|
|15.2|1.962|1.25|1.60|
|26|2.372|1.11|1.28|

At $x=1,T=2.5$ the fitted ratio to the cold cyclotron mass is 2.505. With all neutral couplings removed the apparent mass there is 1.00 to the shown precision, with the same cold orbit. At $x=6$ the inferred mass stays near one. The low-density turnover comes from loss of the density derivative of the gaps and recovery of the dilute DOS. The excess cannot grow indefinitely: at fixed positive density all three Schottky terms freeze out. Below the measured range the ideal inversion can even cease to exist if $S_x$ becomes negative.

A falsifiable cost is a neutral heat capacity. At $x=1$ the first band of doublets alone requires
$A_1w_1\sqrt\pi\, [(\Delta_1/T)/(2\cosh(\Delta_1/(2T)))]^2/0.84$
in units $k_B n_0$, of order one at 2.5 K. Subtracting a density-independent device background would require comparing changes of this quantity with density. The model predicts such a feature and a low-temperature cutoff. It has not been tested against calorimetry, disorder or field-dependent data, and it does not explain every shoulder or the detailed high-density oscillation curve. It demonstrates why the two masses and their cooling trend do not by themselves diagnose incipient flattening.

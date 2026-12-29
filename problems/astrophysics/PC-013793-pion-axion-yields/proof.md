# When does pion conversion dominate the high-energy axion tail?

## Source and normalization

Use the proton-dominated light QCD axion benchmark in the approximation $|g_{ap}|=10^{-10},\,g_{an}=0$, derivative coupling $g_{aN}\partial_\mu a\,\bar N\gamma^\mu\gamma_5N/(2m_N)$, negligible mass kinematically, and unit escape probability. This is a specified nucleon-coupling approximation, not a universal prediction for every QCD axion. Hold the stellar and nucleon collision history fixed. Take the public time-integrated spectral fits of arXiv:2512.04185, Supplement B, for the 1D PROMETHEUS-VERTEX SFHo-s18.8 evolution (18.8 solar mass progenitor, baryonic remnant mass 1.35 solar masses), **1–8 seconds**. Use the production energies and normalization of those fits. No additional propagation dilution is applied. The same source supplies both channels, including the optional pionic component omitted in its main detection forecast.

Let $E$ be in MeV. With $x=(E-o)/e$ and $k=b+1$, the escaping count spectrum is $F(E)=0.01 C x^b e^{-kx}$ above $o$ and zero below. The energy spectrum is $E F(E)$.

| channel | $C$ (per MeV) | $e$ | $b$ | $o$ |
|---|---:|---:|---:|---:|
| $NN\to NN a$ | $1.22\,10^{55}$ | 67.7 | 1.30 | 0 |
| $\pi^-p\to na$ | $4.08\,10^{54}$ | 115.8 | 1.15 | 99.1 |

The normalizing 0.01 is $(g_{ap}/10^{-9})^2$. For threshold $B$, write $x_B=k\max(B-o,0)/e$, $M=0.01 C e\Gamma(k)/k^k$. The upper regularized incomplete gamma function gives
\[
 N(B)=M Q(k,x_B),\quad
 H(B)=o N(B)+M e Q(k+1,x_B).
\]
This follows by changing variable to $kx$. Divide $H$ by seven seconds and multiply by $1.602176634\,10^{-6}$ erg/MeV for a window-mean energy luminosity. The reference means are 67.7 and 214.9 MeV, respectively. In channel order the escaping numbers are $1.419\,10^{54}$ and $9.777\,10^{53}$, energies $1.539\,10^{50}$ and $3.366\,10^{50}$ erg, and luminosities $2.199\,10^{49}$ and $4.809\,10^{49}$ erg/s.

At fixed dispersion and rates per pion, multiplying the thermal population by $r$ multiplies **both** pion spectra by $r$ (one incoming pion in the collision integral). The following $r$ values give equality to bremsstrahlung. Larger values imply pion dominance.

| $B$ (MeV) | count equality | energy equality |
|---:|---:|---:|
| 0 | 1.451 | .4572 |
| 150 | .1011 | .0794 |
| 200 | .04146 | .03522 |
| 250 | .01802 | .01594 |
| 300 | .00805 | .00729 |

The scarce hard particles can matter even when their contribution to cooling is small.

## Dispersion and population varied together

Here is a way to propagate uncertainty without reconstructing a unique momentum distribution from an energy marginal. Resolve the reference pion yield into a positive event measure $d\mu$ over stellar cells, times and collision momenta, whose $E$ marginal is $F_\pi(E)dE$. Write
\[
 \epsilon_\pi(p)=\sqrt{m_\pi^2+p^2}+U(p),\qquad
 E'=E+\delta,\quad d\mu'=q\,d\mu .
\]
For arbitrary shifts and nonnegative weights the new spectrum is the pushforward of $q\,d\mu$ under $E'$. Thus the two tail moments are exactly
\[
 M_j(B)=\int q(E+\delta)^j{\bf1}_{E+\delta\ge B}\,d\mu,\qquad j=0,1.
\]
This includes changes of differential rate as well as occupation if states can be paired, with any new unpaired events added separately. For a continuous monotone energy map, a spectrum per MeV includes the inverse Jacobian. The integral needs **no** extra Jacobian. For independent bounds $q_-\le q\le q_+$ and $\delta_-\le\delta\le\delta_+$ with nonnegative shifted energies, take the two corners to obtain sharp bounds
\[
 q_\pm N_\pi(B-\delta_\pm),\qquad
 q_\pm[H_\pi(B-\delta_\pm)+\delta_\pm N_\pi(B-\delta_\pm)] .
\]
The proof is pointwise monotonicity. This version also covers attractive momentum ranges and uncertainty in collision factors if bounded.

For the physically correlated case, a local potential increment $D=U_{\rm new}(p)-U_{\rm ref}(p)$ changes the Bose occupation by the factor
\[
 {e^{(\epsilon_{\rm ref}-\mu_\pi)/T}-1\over
 e^{(\epsilon_{\rm ref}+D-\mu_\pi')/T}-1}.
\]
At fixed chemical potential in the nondegenerate limit this is $e^{-D/T}$. For positive $D$ at fixed chemical potential this dilute expression is an upper bound on the exact Bose ratio. A chemical shift can be included explicitly. In the heavy-nucleon approximation, energy conservation gives a local axion shift $D$ at fixed nucleon energies. Let $\alpha$ transmit the shift to the tabulated energy, with $\alpha=1$ locally and smaller values allowing redshift. Use the response family
\[
 \delta=\alpha D,\qquad q=r\,e^{-D/T}\left({E+\alpha D\over E}\right)^\nu .
\]
The baseline $\nu=0$ isolates thermal depletion and displacement at fixed remaining rate. $\nu=2$ is a separate sensitivity test for an extra quadratic energy weight, not a determination of the matrix element. Here $r$ accounts only for residual abundance or rate variations, avoiding double counting the thermal factor.

The review arXiv:2603.18167 discusses estimated upward shifts of 40–50 and 100–150 MeV at a representative 30 MeV temperature. Use those **scales** as two possible bands for the *increment* relative to the fitted yield. The reference fit already embodies a pion prescription. If supplied potentials are absolute, subtract the reference self-energy first. The bands are stress tests, not measured errors or a guarantee that a given EOS requires this much additional shift. The input spectrum does not by itself determine $U_{\rm ref}(p)$.

For a constant shift, $\nu=0$, the full new spectrum is $r e^{-D/T}F_\pi(E'-\alpha D)$ and the energy spectrum is $E'$ times this. Here are the predictions for $r=1,T=30$ MeV and $\alpha=.8$ (an explicit transfer choice). Luminosity is the sum of these two channels over the specified interval.

| $D$ MeV | $N_\pi/10^{54}$ | total $L/10^{49}$ erg/s | pion share | pion/NN count ≥200 | pion/NN count ≥250 |
|---:|---:|---:|---:|---:|---:|
| 0 | .9777 | 7.008 | .686 | 24.12 | 55.50 |
| 40 | .2577 | 3.655 | .398 | 8.87 | 21.84 |
| 50 | .1847 | 3.276 | .329 | 6.84 | 17.20 |
| 100 | .03488 | 2.434 | .0967 | 1.69 | 4.99 |
| 150 | .006588 | 2.249 | .0225 | .334 | 1.29 |

Equal total energy occurs at 26.28 MeV and equal counts above 200 and 250 at 116.96 and 158.68 MeV. The constant-shift count decreases because the reference gamma-tail hazard is at most $k/e$ (bound the tail integral from below by fixing its power at its lower endpoint) and $\alpha k/e<1/T$ here. Constant-shift total energy decreases directly by differentiation.

## Sharp nonuniform bounds

Suppose $D$ may vary anywhere in $[l,h]$ across the contributing states, $l\ge0$. For fixed $E$ and $D$ above the inclusion threshold, the log derivative of the weighted moment is
\[
 -1/T+(j+\nu)\alpha/(E+\alpha D)<0
\]
when $(j+\nu)\alpha T<99.1$ MeV as in the calculations below. The **minimum** keeps only events with $E+\alpha l\ge B$ and gives those events shift $h$. All others can be excluded at $l$. The **maximum** includes every event with $E+\alpha h\ge B$ and assigns $D=\max(l,(B-E)/\alpha)$. Integrating these rules against the known marginal is exact for these bounds. Both assignments are measurable and attain them for an unrestricted cell-dependent response. Smooth microscopic potentials are a subset, so the enclosures still hold. They need not be sharp in a more constrained EOS model.

For $\nu=0$ the minimum number is $r e^{-h/T}N_\pi(B-\alpha l)$, and the energy minimum uses $H_\pi(B-\alpha l)+\alpha hN_\pi(B-\alpha l)$ with the same prefactor. The maximum is the uniform-$l$ answer plus
\[
 r B^j\int_{B-\alpha h}^{B-\alpha l}
 F_\pi(E)\exp[(E-B)/(\alpha T)]\,dE.
\]
Consequently just testing uniform endpoints can miss loss or gain of dominance. At the same $T,\alpha,r$ the sharp ratios to NN are

| band in MeV | total energy | count ≥200 | count ≥250 | energy ≥250 | count ≥300 |
|---|---|---|---|---|---|
| 40–50 | .490–.662 | 6.36–9.44 | 15.65–23.68 | 18.31–26.55 | 36.48–55.78 |
| 100–150 | .0230–.107 | .320–1.75 | .942–5.90 | 1.234–6.634 | 2.407–16.12 |

In particular, in the larger-shift band the 250 MeV count dominance can be **lost** under nonuniform dispersion even though both constant endpoints retained it. The corresponding energy dominance survives. With the quadratic rate sensitivity, the count range there becomes 2.16–11.37 and the total energy ratio .0584–.207.

Allowing $T\in[20,40]$ MeV and $\alpha\in[.6,1]$ independently in each emitting cell gives a broader sensitivity test. For $\nu=0$ the integrand increases with both at each fixed positive $D$, so use their respective corners before extremizing over $D$. The 40–50 band then gives total energy ratio .205–.954 and count ratio above 250 of 6.17–37.11. For 100–150 these become .00172–.263 and .0631–16.01. These are envelopes over the response choices, not a distribution over stellar models.

The verifier also checks the incomplete gamma evaluation by independent direct integration. No new supernova hydrodynamic evolution is inferred. Strong degeneracy, condensation, unbounded changes of the matrix element, backreaction on $NN$ production and trapping require additional input. Absent a specified population or potential interval there is no unique unconditional number beyond the reference or a universal claim of pion dominance. The expressions give thresholds and full response bounds that can be updated with tighter microscopic inputs.

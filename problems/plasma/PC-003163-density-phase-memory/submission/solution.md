# PC-3163 · A density-increment phase memory model with a directional kurtosis plateau

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can cascade waves explain the sub-ion plateau in solar-wind density kurtosis?](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

**Partial result**

A coherent density component relaxing into circular wave quadratures gives a closed excess-kurtosis transfer factor and a directional criterion for suppression. An excess of about nine on the reported sub-ion plateau requires substantial residual coherence or common envelope intermittency. Pure random phase at fixed amplitude cannot produce it.

The proposed dephasing and amplitude dynamics are a closure. The observed dispersive branches alone do not identify the phase rates or establish the mechanism in that interval.

## Evolution of a measured quadrature

Take a narrow logarithmic band at scale $l$ below the proton turnover $l_i$. Let $s=\log(l_i/l)$. Model a unit-variance centered density quadrature at injection by $X$ with fourth moment $K_i$. For a wave branch let a random relative phase obey
$$
d\varphi=\Omega(s)\,ds+\sqrt{2D_\varphi(s)}\,dW_s .
$$
Here $\Omega$ is phase advance per unit scale depth, e.g. frequency mismatch times cascade residence time, and $D_\varphi$ is half the variance rate of the additional phase accumulated in transit. Independent detuning increments across many contributing paths give the coherent amplitude
$$
|\langle e^{i\varphi}\rangle|=\exp[-\int_0^s D_\varphi(u)du].
$$
Deterministic dispersion alone only rotates the phase. Use a many-path closure where the residual field after subtracting the coherent part is circular Gaussian independent of $X$. A concrete normalized component evolves by $dY=-D_\varphi Y\,ds+\sqrt{2D_\varphi}\,dB_s$, $Y(0)=X$, in the rotating frame. The resulting unit-variance increment is distributed as
$$
\sqrt f X+\sqrt{1-f}\,G,\qquad f=e^{-2\int_0^s D_\varphi},
$$
with independent standard normal $G$. This dynamical example explicitly transfers variance from a phase-locked pattern to many random quadratures.

Allow also a common positive intensity multiplier $A$ independent of both, multiplying the increment by $\sqrt A$ with $E A=1$. Squaring and taking fourth moments gives
$$
K=E[A^2]\{3+(K_i-3) f^2\}.
$$
Thus at constant envelope an excess falls as $e^{-4\int D_\varphi}$. A plateau above three requires finite accumulated dephasing if $K_i$ is fixed, or an intermittent envelope or continued reinjection. If $D_\varphi=D_0 e^{-ps}$, $p>0$, the approach to the limiting excess $(K_i-3)\exp(-4D_0/p)$ has relative correction $4D_0(l/l_i)^p/p+O((l/l_i)^{2p})$. Constant positive rate instead gives a power law tending to zero excess. These alternatives test scale dependence beyond a peak.

## Directional measurement

Let $C_b$ be the increment variance in the surviving coherent pattern for a space-time baseline $b=(r,\tau)$ and $W_b$ the sum for independent wave branches. For branch $j$ with random-phase spectral weight $P_j$ its contribution is
$$
2\int [1-\cos(k\cdot r-\omega_j(k)\tau)]P_j(k)\,dk .
$$
Use the actual spacecraft frame frequency including flow advection. The normalized model now has $f_b=C_b/(C_b+W_b)$ by projecting the two independent components before normalizing. At common envelope and common standardized pattern law it predicts lower parallel kurtosis precisely when $W_\parallel/C_\parallel>W_{\rm flow}/C_{\rm flow}$. This can hold despite mostly perpendicular wave vectors if the intermittent pattern is still more elongated along the field. In the small spatial lag limit the comparison is between the corresponding directional second spectral moments. A temporal lag and a separation inferred via the flow need not agree for a dispersive branch.

## Checks against the reported regime

Roberts et al. give a temporal sub-ion level near 12 and smaller spatial kurtosis for pairs 1–2 and 1–3 than 2–3, a comparison avoiding probe four. Taking 12 as a central value, constant intensity requires $f=3/\sqrt{K_i-3}$, so even for a hypothetical $K_i=39$ one half of the variance must remain coherent. Conversely complete phase mixing with Gaussian residual requires $E A^2\simeq4$, i.e. intensity coefficient of variation $\sqrt3$. A single uniformly random phase sinusoid of fixed amplitude has kurtosis $3/2$, and independent sums approach three from below. Random phase by itself therefore cannot explain the level.

To falsify the common-envelope closure, estimate the branch variances and intensity moment independently. The quantity $(K_b/E A^2-3)(1+W_b/C_b)^2$ must agree across the baselines and equal $K_i-3$. Independent Gaussian readout noise must first be removed from the variance, while its fourth cumulant vanishes. Correlated branches or a shared fluctuating intensity can otherwise mimic a failure of the angular prediction.

## Prior work on this problem

None

## Sources

[Official statement for PC-3163](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

- [Roberts et al., Fig. 9 and discussion of probe geometry](https://arxiv.org/pdf/2010.12240)

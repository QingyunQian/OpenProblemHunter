# PC-10508 · A conditional crossover distribution with a molecular thermal length and a burst-ordering test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Local onset of thermal equipartition in intermittent high-Reynolds-number turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-010508/)

**Partial result**

Matching three-dimensional logarithmic bands gives a thermal length proportional to kBT/(ρν²). I derive the full crossover distribution for specified singularity spectra, a criterion for whether burst ordering is preserved, and different high-Re predictions for changing outer length versus changing velocity. The crossover need not be a fixed fraction of the local viscous scale.

These are conditional predictions of a spectral closure. Actual three-dimensional statistics, the exponent law and the fate of turbulent fluctuations under thermal backreaction are not inferred from the mean spectrum alone.

## A conditional spectrum that can be rejected

Use a fixed localized, mean-free band with characteristic wavenumber $k$ and fixed logarithmic width. Equipartition in three dimensions gives variance $C_T(k_BT/\rho)k^3$, with $C_T$ determined by the band and transverse projector. Let $h>-1$ be measured in inertial bands before classifying the high-frequency data. Write
$$
l=\eta_h=L Re^{-1/(1+h)},\qquad x=kl,\qquad
V_h(k)=C_v(\nu/l)^2 x^\mu\exp[-a(x^\beta-1)],\quad x\ge1.
$$
Assume $a,\beta>0$, $p=3-\mu>0$, and common coefficients. This models the **excess** turbulent variance above the calibrated thermal floor. Its normalization follows from local Reynolds number one. Assume additive variances, not Gaussianity of the total field. Define crossover by equal conditional contributions, not by the first single noisy band that fluctuates across the mean.

With $\ell_T=C_T k_BT/(C_v\rho\nu^2)$, equality reads
$$
x^p e^{a(x^\beta-1)}=l/\ell_T .
$$
For $l>\ell_T$ there is a unique solution
$$
x(l)=\left[\frac{p}{a\beta}W_0\left(\frac{a\beta}{p}
(e^a l/\ell_T)^{\beta/p}\right)\right]^{1/\beta},\qquad
r_*(l)=l/x(l).
$$
This follows by raising to $\beta/p$ and inverting $y e^y$. For $l\le\ell_T$ thermal power already matches or exceeds the turbulent part at the join, and the model gives only a lower bound $r_*\ge l$ if the first crossing occurs earlier. If $x(l)>k_{\max}l$ the crossing lies beyond the resolved range. These are two distinct censoring flags.

## Statistics and burst ordering

For a prescribed multifractal dimension function $D(h)\le3$, a space-time volume sampling closure is
$$
w(h)=Z^{-1}g(h)Re^{-(3-D(h))/(1+h)}
$$
on a chosen compact exponent interval, with a specified positive prefactor $g$ and normalizing integral $Z$. This is the assumed local-volume weight $(l/L)^{3-D(h)}$, not the weight obtained by counting maxima of bursts. For $E$ the resolved exponent set and $\eta=LRe^{-3/4}$ the subdistribution at $y$ is
$$
\int_E 1\{Re^{3/4-1/(1+h)}/x(\eta_h)\le y\}\, w(h)\,dh .
$$
Add the two censoring masses by integrating $w$ on their respective sets. For a burst class restrict all integrals to its $h$ interval and renormalize by the class probability. For a joint space-time prediction, use the same maps at both arguments of a measured two-point law for $h$. The one-point spectrum cannot fix residence or correlations.

The exact local sensitivity for common band coefficients is
$$
\frac{d\log r_*}{d\log l}=1-\frac{1}{p+a\beta x^\beta}.
$$
If $p+a\beta>1$ then stronger bursts (smaller $h$) cross at shorter absolute lengths but at **larger fractions** $r_*/l$ of their own viscous lengths. For a separated interval of resolved $h$ with this monotonicity, quantiles follow by applying $r_*/\eta$ to the corresponding $h$ quantiles. When $p+a\beta<1$ there can be a reversal near the join, so a universal monotone rescaling of the multifractal cutoff would be incorrect.

## Two high-Re paths

For large $l/\ell_T$, $x\sim[\log(l/\ell_T)/a]^{1/\beta}$. At fixed fluid, temperature and outer velocity, enlarging $L$ gives $l=(\nu/U)Re^{h/(1+h)}$. For fixed $h>0$ this yields
$$
r_*/\eta\sim Re^{3/4-1/(1+h)}
\left[\frac{a(1+h)}{h\log Re}\right]^{1/\beta}.
$$
At $h=0$ the matching factor instead stays fixed. Raising $U$ at fixed $L,\nu$ decreases $l/\ell_T$, eventually leaving the model's matched regime if continued formally. This path must of course stop before violating low Mach number. Reynolds number alone cannot specify the thermal correction.

## A test distinguishing variable cutoff from early suppression

Calibrate equilibrium variance with the identical spatial band and numerical truncation. Fit the excess envelope in resolved bins separately from the crossing bins. With the closure above, at the observed crossing
$$
p\log x+a(x^\beta-1)-\log(l/\ell_T)=0
$$
in every exponent class. Fit coefficients on one set of independent large-eddy time blocks and test this residual on held-out blocks, retaining interval information from adjacent wavenumber bins and flags for unresolved classes. A suppression factor $0<s_h\le1$ multiplying the excess spectrum shifts the residual to $\log s_h$. Changing the inertial-to-viscous normalization has the same effect, so a causal attribution needs matched deterministic and fluctuating ensembles or a noise-strength intervention. Gaussian one-band histograms alone do not measure this residual.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010508/)

- [Fluctuating hydrodynamics and thermal crossover](https://doi.org/10.1103/physreve.105.065113)

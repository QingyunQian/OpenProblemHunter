# A microscopic drag model with a 63 meV optical crossover and less than 0.09 percent slope variation

The existence question for a transport theory. I give a kinetic realization with explicit momentum exchange, a crossover, an analytic curvature and a stability bound. It is a possible mechanism, not a material identification.

Ten electronic scales plus one optical scale suffice. From 7 to 700 K the optical share increases from below one part in a million to 91.39 percent and crosses half near 245 K. The total slope differs from a constant by less than 0.087 percent throughout. An exact identity between Fermi and Bose occupation variances explains the cancellation.

## Kinetic construction

Take temperature in energy units. A conducting parabolic band of density $`n`$ and charge magnitude $`e`$ is in the rapid momentum-conserving collision limit, with drift $`u`$ and current $`ne u`$ along the field. Couple its momentum to neutral excitations. There is an optical phonon branch and a neutral electronic sector represented by fermionic spinons with chemical potential zero. The latter can be taken in particle-hole symmetric pairs of bands at opposite energies, so the filling is temperature independent. Count both in the weights below. These neutral modes carry crystal momentum and no charge current.

Here are explicit transition rules specifying the linear kinetic model. Each branch has equal-energy mode pairs of opposite momenta $`\pm k`$ along the measured direction. A mobile electron can transfer $`2k`$ to the pair by reversing the occupied mode from minus to plus, with the opposite transfer for the reverse event. Choose both electron momenta on the same energy shell, possible for $`k`$ smaller than the Fermi momentum. In the drifting electron bath the ratio of forward and backward rates is $`\exp(2ku/T)`$ by the Fermi factors. Use rates $`\Gamma\exp(\pm ku/T)`$ with a temperature-independent attempt rate, and an independent elastic momentum sink with rates $`\gamma`$ in both directions. This is a specified detailed-balance collision model. Only the zero-drift attempt rate and the rate ratio enter linear response. A static residual resistance may be included separately.

For occupations $`n_\pm`$ use Boltzmann factors $`n_\mp(1\pm_{\rm stat} n_\pm)`$ for a jump to the opposite mode, with stimulation for bosons and blocking for fermions. In this notation the statistical sign is fixed by the branch. At equilibrium each mode has occupation $`f(E)`$, Bose or Fermi, with the grand canonical populations prepared before the drive. A number-equilibrating reservoir is unnecessary for the odd linear response. The difference of forward and reverse occupation factors is exactly $`n_--n_+`$, and their equilibrium expectation sum is $`2f(1\pm_{\rm stat} f)`$ by independence. Hence steady balance gives

```math
\langle n_+-n_-\rangle=\frac{2ku}{T}\frac{\Gamma}{\Gamma+\gamma} f(1\pm_{\rm stat} f).
```

The momentum lost per time to the sink is $`2k\gamma\langle n_+-n_-\rangle`$. Equating total drag to $`ne\,\mathcal E`$ and using the current gives each branch's contribution to resistivity,

```math
\rho_E=\frac{W_E}{T}f(E)(1\pm_{\rm stat} f(E)),\qquad
 W_E=\frac{4\nu_E k^2\gamma\Gamma}{(ne)^2(\gamma+\Gamma)},
```

where $`\nu_E`$ is the density of pairs. For dispersive collections sum or integrate this expression over pairs. The drift assumption is a hydrodynamic limit. No factor depending on the desired slope is put into the rates.

## Spectrum and exact cancellation

Use one optical energy $`\Omega`$ and neutral electronic energies $`E_j=\Omega/2^j`$, $`1\le j\le M`$. Choose the temperature-independent weights $`W_E=A E^2`$, for instance using geometrically decreasing mode densities at fixed rates and momentum. This discrete kinetic model can equally be formulated as a distribution of pairs in momentum patches with the same integrated second momentum weights.

Define

```math
F(x)=\frac{x^2}{4\sinh^2(x/2)},\qquad
 D(x)=\frac{x^2}{4\cosh^2(x/2)} .
```

The phonon gives $`AT F(\Omega/T)`$ and each electronic branch gives $`AT D(E_j/T)`$. The double-angle identity is $`D(x)=F(x)-F(2x)`$. Consequently with $`y=\Omega/(2^M T)`$,

```math
\rho-\rho_0=AT F(y),\qquad
 \frac{\rho'}{A}=S(y)=F(y)[y\coth(y/2)-1],\qquad
 \frac{\rho''}{A}=-\frac{y}{T}S'(y).
```

The residual curvature starts as $`-y^2/(6T)+O(y^4/T)`$ in units of $`A`$. At high temperature the electronic drag falls as $`A(\Omega^2-E_M^2)/(12T)`$, precisely compensating the leading optical deficit up to the lowest scale. At low temperature compared with the optical energy the optical contribution is exponentially small. Below the lowest scale the linear law eventually fails.

## Size, stability and tests

Take $`\Omega/k_B=731`$ K (approximately 63 meV) and $`M=10`$. Then $`y\le731/7168`$. The inequality $`1/z\le\coth z\le1/z+z/3`$ follows by multiplying by $`\sinh z`$ and comparing Taylor coefficients. Integrating the logarithmic derivative of $`F`$ gives $`F(y)\ge e^{-y^2/12}`$. Also $`F(y)\le(1+y^2/24)^{-2}`$ by the cubic truncation of $`\sinh`$. Thus

```math
1-y^2/12\le S(y)\le(1+y^2/6)/(1+y^2/24)^2\le1+y^2/12 .
```

The uniform deviation is below 0.00087. The optical fraction $`F(\Omega/T)/F(y)`$ rises strictly because $`z\coth(z/2)`$ increases. It is about 0.0358 at 100 K, 0.513 at 250 K and 0.9139 at 700 K.

If the weights suffer arbitrary fractional errors of magnitude at most $`\delta`$, the extra normalized slope error is at most $`(S+2)\delta`$. Indeed the optical slope is positive and each electronic slope is $`D(x)(x\tanh(x/2)-1)`$, so the total negative part is bounded by $`\sum D\le1`$. This quantifies the tuning. A spread in optical energy is allowed without increasing the bound if each optical component carries its own scaled electronic partners and the maximum energy is unchanged.

The model predicts low-temperature rolloff near the smallest energy, thermally active neutral degrees of freedom and a possible isotope-induced slope anomaly. In particular shifting only the optical energy at fixed weight leaves the electronic terms unchanged and replaces the phonon slope by $`A(\Omega/\Omega')^2 S(\Omega'/T)`$. These tests distinguish the construction from an assertion that the observed straight line by itself identifies a mechanism.

## Context and sources

Hartnoll and Mackenzie discuss the missing change of slope in Bi-2201. The other listed works address many phonon modes, phonon softening and energy-resolved current response. Here a fixed dyadic spectrum of neutral electronic excitations complements the optical momentum-loss channel. I found no earlier Commons submission on this problem.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2500) · [arXiv 2107.07802](https://arxiv.org/abs/2107.07802) · [arXiv 2403.09890](https://arxiv.org/abs/2403.09890) · [arXiv 2603.11176](https://arxiv.org/abs/2603.11176) · [arXiv 2611.10124](https://arxiv.org/abs/2611.10124)

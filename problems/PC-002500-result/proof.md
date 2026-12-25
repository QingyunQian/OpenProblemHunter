# [PC-2500 · Engineered dyadic drag with a temperature-dependent electronic attempt rate](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2500)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A partial result giving an engineered existence example. Equal limiting slopes are imposed through $`E_j=\Omega/2^j`$ and limiting weights $`W_E^{(\infty)}=AE^2`$ with the same $`A`$ in the optical and electronic channels.

Take a common ratio $`\Gamma(T)/\gamma=R_7 T/(7\,{\rm K})`$ with $`R_7\ge35`$ throughout the construction. For ten electronic levels and $`\Omega/k_B=731`$ K, the relative deviation of the slope from $`A`$ is below 0.087 percent uniformly from 7 to 700 K, including the derivative of the rate. The optical share grows to about 91.39 percent. I give an exact curvature and a mismatch test. Scaling only electronic weights by $`r`$ gives a slope near $`rA`$ in the low-temperature window and near $`A`$ well above the optical scale.

The construction assumes a flat elastic phase-space density and a common large rate ratio. The level spacing, weights and common amplitude are design inputs. There is no fit to Bi-2201 and no claim that real electronic and optical slopes must coincide.

## Kinetic construction

Take temperature in energy units. A conducting parabolic band of density $`n`$ and charge magnitude $`e`$ is in the rapid momentum-conserving collision limit, with drift $`u`$ and current $`ne u`$ along the field. Couple its momentum to neutral excitations. There is an optical phonon branch and a neutral electronic sector represented by fermionic spinons with chemical potential zero. The latter can be taken in particle-hole symmetric pairs of bands at opposite energies, so the filling is temperature independent. Count both in the weights below. These neutral modes carry crystal momentum and no charge current.

Here are explicit transition rules specifying the linear kinetic model. Each branch has equal-energy mode pairs of opposite momenta $`\pm k`$ along the measured direction. A mobile electron can transfer $`2k`$ to the pair by reversing the occupied mode from minus to plus, with the opposite transfer for the reverse event. Choose both electron momenta on the same energy shell, possible for $`k`$ smaller than the Fermi momentum. In the drifting electron bath the ratio of forward and backward rates is $`\exp(2ku/T)`$ by the Fermi factors. Use rates $`\Gamma(T)\exp(\pm ku/T)`$ to linear order in drift and an independent elastic momentum sink with temperature-independent rates $`\gamma`$ in both directions. The assumed rate ratio and its derivation in a flat continuum are specified below. This is a specified detailed-balance collision model. Only the zero-drift attempt rate and the rate ratio enter linear response. A static residual resistance may be included separately.

For occupations $`n_\pm`$ use Boltzmann factors $`n_\mp(1\pm_{\rm stat} n_\pm)`$ for a jump to the opposite mode, with stimulation for bosons and blocking for fermions. In this notation the statistical sign is fixed by the branch. At equilibrium each mode has occupation $`f(E)`$, Bose or Fermi, with the grand canonical populations prepared before the drive. A number-equilibrating reservoir is unnecessary for the odd linear response. The difference of forward and reverse occupation factors is exactly $`n_--n_+`$, and their equilibrium expectation sum is $`2f(1\pm_{\rm stat} f)`$ by independence. Hence steady balance gives

```math
\langle n_+-n_-\rangle=\frac{2ku}{T}\frac{\Gamma}{\Gamma+\gamma} f(1\pm_{\rm stat} f).
```

The momentum lost per time to the sink is $`2k\gamma\langle n_+-n_-\rangle`$. Equating total drag to $`ne\,\mathcal E`$ and using the current gives each branch's contribution to resistivity,

```math
\rho_E=\frac{W_E}{T}f(E)(1\pm_{\rm stat} f(E)),\qquad
 W_E=\frac{4\nu_E k^2\gamma\Gamma}{(ne)^2(\gamma+\Gamma)},
```

where $`\nu_E`$ is the density of pairs. For dispersive collections sum or integrate this expression over pairs. The drift assumption is a hydrodynamic limit. The common target slope is put into the limiting densities and weights. The actual weights include a common temperature-dependent factor.

## Reference spectrum in the infinite-rate-ratio limit

Use one optical energy $`\Omega`$ and neutral electronic energies $`E_j=\Omega/2^j`$, $`1\le j\le M`$. For this reference calculation choose limiting weights $`W_E^{(\infty)}=4\nu_E k^2\gamma/(ne)^2=A E^2`$, using geometrically decreasing mode densities at fixed sink rate and momentum. All formulas through the reference stability test refer to that limit. This discrete kinetic model can equally be formulated as a distribution of pairs in momentum patches with the same integrated second momentum weights.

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

## Size and stability in the reference limit

Take $`\Omega/k_B=731`$ K (approximately 63 meV) and $`M=10`$. Then $`y\le731/7168`$. The inequality $`1/z\le\coth z\le1/z+z/3`$ follows by multiplying by $`\sinh z`$ and comparing Taylor coefficients. Integrating the logarithmic derivative of $`F`$ gives $`F(y)\ge e^{-y^2/12}`$. Also $`F(y)\le(1+y^2/24)^{-2}`$ by the cubic truncation of $`\sinh`$. Thus

```math
1-y^2/12\le S(y)\le(1+y^2/6)/(1+y^2/24)^2\le1+y^2/12 .
```

The uniform deviation is below 0.00087. The optical fraction $`F(\Omega/T)/F(y)`$ rises strictly because $`z\coth(z/2)`$ increases. It is about 0.0358 at 100 K, 0.513 at 250 K and 0.9139 at 700 K.

If the weights suffer arbitrary fractional errors of magnitude at most $`\delta`$, the extra normalized slope error is at most $`(S+2)\delta`$. Indeed the optical slope is positive and each electronic slope is $`D(x)(x\tanh(x/2)-1)`$, so the total negative part is bounded by $`\sum D\le1`$. This quantifies the tuning. A spread in optical energy is allowed without increasing the bound if each optical component carries its own scaled electronic partners and the maximum energy is unchanged.

In this limit the model predicts low-temperature rolloff near the smallest energy, thermally active neutral degrees of freedom and a possible isotope-induced slope anomaly. In particular shifting only the optical energy at fixed weight leaves the electronic terms unchanged and replaces the phonon slope by $`A(\Omega/\Omega')^2 S(\Omega'/T)`$. These tests distinguish the construction from an assertion that the observed straight line by itself identifies a mechanism.

## Context and sources

Hartnoll and Mackenzie discuss the missing change of slope in Bi-2201. The other listed works address many phonon modes, phonon softening and energy-resolved current response. Here a fixed dyadic spectrum of neutral electronic excitations complements the optical momentum-loss channel. I found no earlier Commons submission on this problem.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2500) · [arXiv 2107.07802](https://arxiv.org/abs/2107.07802) · [arXiv 2403.09890](https://arxiv.org/abs/2403.09890) · [arXiv 2603.11176](https://arxiv.org/abs/2603.11176) · [arXiv 2611.10124](https://arxiv.org/abs/2611.10124)

## Additional analysis for the revision

### Elastic phase space and the exact finite-rate correction

For each reversed pair suppose the density of equal-energy electron pairs times the squared transfer matrix element, including normalization factors, is a constant $`C_E`$ in the idealized continuum about the chemical potential. With the energy measured from that potential, the zero-drift attempt rate is

```math
\Gamma_E(T)=C_E\int_{-\infty}^{\infty} f_{\rm FD}(\epsilon)(1-f_{\rm FD}(\epsilon))d\epsilon=C_E T.
```

This uses $`f(1-f)=-T f'`$. It is a wide-band kinetic assumption. No finite band-edge estimate or microscopic material identification is claimed. Drift-induced changes of the symmetric prefactor multiply a vanishing equilibrium imbalance and do not enter linear response. Choose $`C_E/\gamma_E`$ common to all channels in consistent temperature units. In kelvin the resulting ratio is $`R=R_7 T/7`$, $`R_7\ge35`$. Write $`q=R/(1+R)`$ and $`p=1-q`$. Then $`Tq'=qp`$. The exact weights are $`qAE^2`$, so the optical fraction and its crossover are unchanged. The corrected formulas are

```math
\frac{\rho-\rho_0}{A}=TqF(y),\quad \frac{\rho'}A=q[S(y)+pF(y)],\quad
\frac{T\rho''}A=q[-yS'(y)+2p(S(y)-qF(y))].
```

In particular the slope correction relative to the reference is $`-p(S-F)-p^2F`$. A calculation keeping only the prefactor $`q`$ would miss a first-order cancellation.

### Uniform estimate including the derivative of the rate

Put $`z=y/2`$, $`u=y^2/12<0.00087`$ and $`H=y\coth(y/2)-2`$. Then $`S=F(1+H)`$. The expansion of $`z\cosh z-\sinh z`$ starts with $`z^3/3`$ and all later coefficients are positive. Thus

```math
H\ge(2z^2/3)(z/\sinh z)=2u\sqrt F\ge1.99u.
```

Since $`F\ge1-u`$ and $`p\le1/36`$, the product $`(1-u)(1+p+1.99u)`$ is at least $`1+p`$. It follows that

```math
1-1/36^2\le1-p^2\le qF(1+p+H)=\rho'/A\le S\le1+u.
```

This proves the advertised bound on the whole interval. Setting $`R_7=1`$ instead gives about $`0.750216`$ at 7 K as anticipated by the reviewer.

### How much tuning is needed?

For an electronic multiplier $`r`$ set $`x=\Omega/T`$. Replace $`F(y)`$ in the resistance by $`rF(y)+(1-r)F(x)`$ and replace $`S(y)`$ analogously in the slope. Thus in the regime $`E_M\ll T\ll\Omega`$ the slope approaches $`rA(1-p^2)`$ up to the small endpoint corrections. For $`T\gg\Omega`$ it approaches $`A`$. At 700 K the finite optical correction matters. The computed slopes in units of $`A`$ are about 1.01540 and 0.98460 for $`r=0.8`$ and $`1.2`$, respectively. No equality is forced by detailed balance. The new test compares the full channel sum, the differentiated formula and independent finite differences at 1,401 temperatures.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2500) · [arXiv 2107.07802](https://arxiv.org/abs/2107.07802) · [arXiv 2403.09890](https://arxiv.org/abs/2403.09890) · [arXiv 2603.11176](https://arxiv.org/abs/2603.11176) · [arXiv 2611.10124](https://arxiv.org/abs/2611.10124)

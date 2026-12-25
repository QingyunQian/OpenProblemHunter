# An emission-coupled vibronic reset channel reverses pulsed photon statistics

Constructive mechanism test at both pump wavelengths, with full-pulse factorial moments, intra-pulse re-excitation and independent metal emission.

One hot-ground-state repump rate held fixed while the cold absorption changes gives molecular coincidences 1.644 and 0.275 at 520 and 590 nm. Adding 40 percent Poisson background gives 1.232 and 0.739. All four fall inside the quoted intervals. Equalizing the two absorption rates removes the bunching in this scan.

## Levels and pulse

Use cold and vibrationally excited ground levels $`G,V`$, an upper vibronic pump manifold $`H`$ and a relaxed electronic excited level $`E`$. The lossy mode is resonant with $`E\leftrightarrow V`$, not the pump transition. In its rotating frame use

```math
H_{\rm int}/\hbar=g(a^\dagger|V\rangle\langle E|+a|E\rangle\langle V|).
```

All rates below are inverse femtoseconds. Use $`g=0.061`$, loss $`\kappa=0.16`$, $`H\to E`$ relaxation 0.12, $`V\to G`$ relaxation 0.002 and pure coherence decay 0.04. This puts $`2\hbar g`$ near 80 meV. The one-excitation coherence poles of the damped two-amplitude model are split since $`g>|\kappa/2+0.002/2-0.04|/2`$ at zero pump. This condition concerns the poles, not a guarantee of resolved experimental peaks.

During a 120 fs square pulse take incoherent transitions $`G\to H`$ and $`V\to H`$ at

```math
P(\lambda)=0.0004(0.0035/0.0004)^{(\lambda-520)/70},\qquad R=0.00125,
```

with wavelength in nm. Both turn off together. These are effective absorption rates into rapidly relaxing bands, allowing different upper vibrational sublevels to feed the same relaxed state. For each transition $`i\to j`$ use rate times $`\mathcal D[|j\rangle\langle i|]`$. Use $`\kappa\mathcal D[a]`$ and $`0.08\mathcal D[|E\rangle\langle E|]`$ for loss and dephasing, with the standard half anticommutator convention. The inter-pulse interval at 80 MHz is 12.5 ns, far longer than the model reset time, so start each pulse in $`G,0`$.

## Counting all photons

Let $`\rho(z)=\sum_l z^l\rho_l`$ count losses during the pulse. Add $`(z-1)\kappa a\rho(z)a^\dagger`$ to the ordinary Lindblad equation. For $`D_j=\partial_z^j\rho(1)`$ solve

```math
\dot D_j=\mathcal L D_j+j\kappa aD_{j-1}a^\dagger,\qquad j=0,1,2 ,
```

omitting the second term at zero. The code stores the diagonal populations and the imaginary part of each $`E,n`$ to $`V,n+1`$ coherence. This subspace closes: the Hamiltonian couples only these pairs, transfer jumps feed populations, and a photon jump shifts both coherence indices down together. Dephasing and half the loss rates damp the coherence. No factorization of molecule and mode is made.

At switch-off $`N=a^\dagger a+|H\rangle\langle H|+|E\rangle\langle E|`$ counts remaining excitations. Every one eventually leaves through the counted port because the other jumps conserve $`N`$, relaxation out of $`H`$ is positive and no positive-excitation invariant dark state exists. Thus the final generating function is $`\mathrm{Tr}\,z^N\rho(z)`$ evaluated from the switch-off state. This gives

```math
m=\mathrm{Tr}(D_1+N D_0),\quad f_2=\mathrm{Tr}(D_2+2N D_1+N(N-1)D_0),\quad g_{\rm mol}=f_2/m^2 .
```

A constant collection efficiency or fixed branching fraction of the plasmon loss independently thins counts and leaves this ratio unchanged. For independent Poisson background of fraction $`b`$ in the detected mean, factorial moments give $`g_{\rm raw}=1+(1-b)^2(g_{\rm mol}-1)`$. A blank has unity. Independent pulses make the satellite denominator $`m^2`$ for signal alone. Do not use the instantaneous intracavity correlation in its place.

## Predictions and controls

| pump nm | signal mean before thinning | molecular | with $`b=0.4`$ |
|---:|---:|---:|---:|
|520|0.04879|1.6438|1.2318|
|530|0.06598|1.2290|1.0824|
|540|0.08895|0.9251|0.9730|
|550|0.11944|0.7026|0.8929|
|560|0.15953|0.5401|0.8344|
|570|0.21157|0.4217|0.7918|
|580|0.27792|0.3361|0.7610|
|590|0.36054|0.2750|0.7390|

A rare 520 nm first absorption can create a second absorption opportunity in $`V`$ at over three times the initial rate. At 590 nm the same opportunity is weaker than cold absorption. Removing the hot pump gives molecular ratios 0.036 and 0.044. Setting $`R=P`$ gives 0.582 and 0.600. Taking $`R=0.0011`$ or $`0.0014`$ keeps both signs, with blue molecular ratios 1.465 and 1.819. The bare background has no ability to change the sign of $`g-1`$ in this model. The raw and corrected results are correlated data and should not be treated as four independent likelihood factors.

A direct test is a delayed weak second pulse probing $`V`$ after a first photon. The enhancement should disappear as the hot ground level relaxes. Rates measured in that test would constrain the assumed spectral law. The calculation checks a mechanism, without requiring a second electronic excitation on the molecule. The code compares maximum photon numbers four and seven and time steps 120/144 and 120/288 fs, respectively, requiring changes below $`10^{-5}`$ on the wavelength grid.

## Context and sources

Ojambati et al. provide the experiment and the emission-coupling setting. I test one sufficient vibronic mechanism using a tilted loss generator, including the photons emitted after each pulse. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3751) · [Source 1](https://www.nature.com/articles/s41467-019-08611-5)

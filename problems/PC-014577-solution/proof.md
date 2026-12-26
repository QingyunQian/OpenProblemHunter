# Detecting the half channel by energy spectroscopy around the open strip

**Proposed signal.** Drive a traveling modulation of the Hamiltonian density around the perimeter. Measure a signed inverse-square spectral moment of its low-energy response, with the linear charge wave removed. The combination $`4W_4-2W_2`$ should be **1.5** for a boson plus a chiral Majorana, **1** for one boson and **2** for two co-propagating bosons. Use $`m=3`$ as an internal check. There is no need to resolve a single neutral fermion or count weak peaks one by one. Below I specify the assumptions and the controls needed before interpreting this distinction.

## From the ladder Hamiltonian to a microscope observable

Use the open Hofstadter–Bose–Hubbard rectangle with plaquette phase $`2\pi/6`$, near isotropic hopping, $`N=(L_x-1)(L_y-1)/6`$, and the selected repulsion $`U`$. For instance fix $`L_x=37`$ and use $`N=6(L_y-1)`$. Prepare the low-temperature state, check bulk incompressibility and determine the bulk response gap with a central probe. Scan $`U/J`$ and hopping anisotropy where a paired edge is sought. Widths up to six provide important controls given the integer central charges seen by [Palm et al.](https://arxiv.org/abs/2407.18873).

Let $`h_i`$ contain $`U n_i(n_i-1)/2`$, the local potential term and half each incident Peierls hopping term, including its Hermitian conjugate. Thus $`\sum_i h_i=H`$. Let $`s`$ run around the entire boundary of length $`P`$, winding once along the top, short end, bottom in reverse and other short end. Use smooth corners and extend the phase normally inward across the edge region. With $`w_i`$ unity over that region and tapered only where low-energy weight is negligible, synthesize

```math
H_{-m}=\sum_i w_i e^{2\pi i m s_i/P}h_i,\qquad
N_{-m}=\sum_i w_i e^{2\pi i m s_i/P}n_i .
```

Use a density-only drive, an energy drive and two phase-controlled combinations. For $`O=H_{-m}+\alpha N_{-m}`$ apply $`\delta H=g(Oe^{-i\omega t}+O^\dagger e^{i\omega t})`$. Below, $`\hbar=1`$, $`g`$ is a calibrated dimensionless amplitude and $`\alpha`$ has energy units. Test both winding directions. The return edge has the opposite longitudinal momentum for the same winding.

This requires more control than a moving potential. Modulate real tunnel magnitudes at fixed Peierls phases with the average of the endpoint patterns and co-modulate the onsite energies and interaction. One implementation target is site-resolved lattice-depth and bond-barrier control with compensating light shifts. Calibrate the linear response of $`J_x,J_y,U`$ and the potential separately by isolated-link oscillations, doublon spectroscopy and density shifts. Invert the measured control matrix. Check its rank and unintended flux changes. In the hard-core limit the projected onsite interaction vanishes. At finite $`U`$ a hopping-only pattern is insufficient. [Local kinetic-energy readout](https://arxiv.org/abs/2312.13268) and [superlattice coupling control](https://arxiv.org/abs/2405.19322) support ingredients of this construction. Simultaneous patterned control in a wide flux ladder is an experimental requirement of the proposal.

Read the deposited energy from density and doublon snapshots and phase-adjusted isolated-link rotations mapping each hopping quadrature to population imbalance, on repeated preparations covering disjoint bond sets. Subtract matched no-drive shots. Alternatively measure the quadrature out of phase with the modulation by freezing at several drive phases and evaluating the same observables. Check response linearity by reducing $`g`$. Take the long-pulse linear-response spectrum or fit a calibrated finite-pulse convolution before integrating. With $`\omega>0`$ the net absorption rate divided by $`2\pi g^2\omega`$ gives

```math
S_O(\omega)=\sum_{a,b}(p_a-p_b)|\langle b|O|a\rangle|^2
\delta(\omega-E_b+E_a)
```

for $`\omega=E_b-E_a`$, including stimulated emission. Here the $`p_a`$ are equilibrium populations. Use the integral of $`(S_O-S_{O^\dagger})/\omega^2`$ over the positive subgap edge lines. The subtraction folds in negative frequencies. Also retain the two directional spectra separately to test chirality. Exclude elastic leakage, fit the pulse shape and integrate all members of a split low-energy multiplet. Do not extend the conformal sum through the bulk continuum.

The integrated result is a Hermitian quadratic form in $`(1,\alpha)`$, measured by the two individual modulations and their in-phase and quadrature combinations in calibrated common units. In the forward chiral sector call its entries $`A_{HH},A_{HN},A_{NN}`$. Form

```math
W_m=A_{HH}-|A_{HN}|^2/A_{NN}.
```

Equivalently null the linear charge line by minimizing over complex $`\alpha`$. Verify $`A_{NN}>0`$ and use the charge line to identify the direction. A second neutral spectral feature can contribute even if its frequency coincides with the charge velocity.

## Prediction

Assume a unitary, effectively chiral edge in the scaling window with one level-one $`U(1)`$ charge current and the candidate neutral sector. Check that the density line carries level one by integrating its signed **unweighted** spectral strength, expected to be $`m`$ for the above normalization. Check the perimeter harmonic assignment by looking for a common fundamental spacing in each branch. For a sector $`a`$ with edge velocity $`v_a`$ write $`\epsilon_a=2\pi v_a/P`$. Its energy Fourier mode is $`\epsilon_a L^{a}_{-m}`$, up to a constant times the charge current and subleading operators. The coefficient follows by matching the zero mode to the edge Hamiltonian. A density derivative in a microscopic definition of the energy density also contributes to that current, with a complex momentum-dependent coefficient.

The level-one current satisfies $`[J_m,J_{-m}]=m`$ and $`[L_m,J_{-m}]=m J_0`$. In a fixed charge sector of charge $`Q`$ the subtraction removes the linear admixture, including the charge zero-mode piece of the stress tensor. In particular the charged vacuum still has two-boson descendants after the single-boson line is removed. A neutral Majorana contributes through **pairs**, allowed by bosonic probes. A purely linear density probe misses this weight.

For a chiral conformal tower, $`L_{-m}`$ raises energy by $`m\epsilon_a`$. Thus division by the actual transition energy squared cancels $`\epsilon_a^2`$. Using [the Virasoro algebra](https://arxiv.org/abs/1511.04074) in the plane convention,

```math
[L_m,L_{-m}]=2mL_0+\frac c{12}m(m^2-1),
```

the signed moment gives

```math
m W_m = \frac{c_{\rm edge}}{12}(m^2-1)+2\mathcal H .
```

Here $`\mathcal H`$ is the sum of mean conformal levels after subtracting $`Q^2/2`$ for the fixed charged sector. It can include thermal occupation and neutral primary weight. The current projection subtracts $`Q^2/m`$ from the charged moment in addition to canceling the arbitrary linear admixture. The intercept cancels between harmonics on the same ensemble. Therefore

```math
\widehat c=4W_4-2W_2,\qquad 3W_3-2W_2=5\widehat c/12 .
```

Both relations allow unequal velocities. At zero temperature in the identity sector, the predicted values of $`mW_m`$ are

| candidate | $`m=2`$ | 3 | 4 |
|---|---:|---:|---:|
| one boson | .25 | .66667 | 1.25 |
| boson and neutral Majorana | .375 | 1 | 1.875 |
| two bosons | .50 | 1.33333 | 2.50 |

For example the Majorana vacuum norm is $`\sum_{0<r<m/2}(m/2-r)^2`$ over half-integers $`r`$. For a boson it is $`\tfrac12\sum_{r=1}^{m-1}r(m-r)`$. [check.py](check.py) independently sums pair and thermally assisted transitions with Bose and Fermi occupations, adds a complex current contamination and recovers the table and all three central charges with a nonzero thermal intercept as well.

The tabulated boson controls assume the physical stress tensor after current subtraction. For multiple independent conserved currents, resolve them with additional transverse density patterns and project the entire one-current subspace by the matrix Schur complement. A hidden linear current can contaminate the test. If current saturation, normalization or chirality cannot be checked, report an inconclusive measurement. Ordinary nonchiral ladder liquids can have integer entanglement central charge without a chiral perimeter response. They must fail the single-direction, spatial localization or gapped-interior tests. Inspect a pulse on a long side and follow its energy and density propagation around the return path. A half-unit residual above the charge boson, localized at the edge and traveling in its direction, selects the Ising stress sector of a Majorana among the stated alternatives. The measurement alone does not establish the bulk anyon content.

## Resolution and width budget

Use $`J`$ as energy unit and the lattice spacing as length unit. The following are **design values**, to be replaced by measured dispersions, gaps and edge penetration. Take $`v_c=.60`$, $`v_n=.35`$, bulk gap .40 and interedge mass $`M=.40\exp[-(L_y-1)/\xi]`$. Require $`M<.1\epsilon_n`$ for a clean finite-size tower, as well as saturated edge profiles on varying $`w_i`$. Estimate $`\xi`$ independently from transverse decay or splitting versus width. For $`L_x=37`$ the ratios $`M/\epsilon_n`$ are

| legs | 7 | 8 | 9 | 11 | 13 |
|---|---:|---:|---:|---:|---:|
| $`\xi=1.4`$ | .210 | .105 | .053 | .013 | .003 |
| $`\xi=2`$ | .761 | .472 | .293 | .113 | .043 |

Thus I would begin at nine legs, checking eleven and thirteen. For a two-site decay length the thirteen-leg sample is the first of those three to pass. This estimates the spectroscopy window, conditional on the phase existing. At eleven legs $`P=92`$, the lowest and highest probes here are .0478 and .1639 in energy units. Allow linewidth and thermal margins to the bulk. For example $`J/h_{\rm Planck}=500`$ Hz gives a neutral $`m=4`$ frequency about 47.8 Hz. At 100 ms pulse length the inverse duration is 10 Hz. Lengthen to resolve smaller separations or integrate both towers with the frequency weighting. Check results against pulse length, temperature and perimeter length. A short pulse integrated down to zero frequency with the inverse-square weight would be unreliable.

For scale, a resonant vacuum neutral line with $`g=.015`$ and that 100 ms square pulse has leading transition probability $`(g\omega t)^2 W_4^{\rm neutral}\simeq.032`$, since $`W_4^{\rm neutral}=.15625`$. Ideal single-excitation counting would give a .0028 standard error at 4,000 shots. This is a sensitivity target. Actual energy tomography requires its own variance budget and may cost considerably more. Calibrate on a one-channel reference, propagate the measured shot covariance through the projection, and require the combined systematic allowance plus confidence half-width below .25 in $`\widehat c`$. Independent moment errors of .015 give a statistical standard error of .067 for the two-harmonic difference.

Finally check the assumptions behind Fourier quantization. If velocity varies appreciably at corners, infer the propagation time coordinate around the edge by pulse tracking. A common spatial variation can be removed by using uniform phase in travel time. With different profiles use resolved frequency bands and sector-specific matched patterns, or reject the extraction. Repeat the test at longer length with adequate width to control irrelevant operators and residual hybridization. A plateau near 1.5 consistent with the third harmonic and charge and chirality checks supports a gapless Majorana branch on the resolved scales. A resolved integer result excluding 1.5 under the same checks rules out that extra gapless branch in the window. Absence of signal from a narrow, hot or strongly hybridized strip does not exclude the phase at larger widths. The proposal complements [density-based edge spectroscopy](https://arxiv.org/abs/2306.01624) with a normalized energy sum sensitive to the neutral channel.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

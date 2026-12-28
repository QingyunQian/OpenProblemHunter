# Conditional charge-nulled spectral moment for an assumed chiral edge theory

The charge counterterm must be applied physically before the final drive. The new staged calibration includes its errors and preparation count. The lower point budgets presume successful independent calibration and, for reverse loading, the postulated many-body fidelity.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9301#issuecomment-8107589390) identified the large chemical-potential drive and requested a calibration and explicit feasibility limits.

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

For scale, a resonant vacuum neutral line with $`g=.015`$ and that 100 ms square pulse has leading transition probability $`(g\omega t)^2 W_4^{\rm neutral}\simeq.032`$, since $`W_4^{\rm neutral}=.15625`$. Ideal binary counting of that one transition would give a .0028 standard error in **probability** at 4,000 shots. This does not give the precision of the microscopic energy measurement or of $`\widehat c`$. The following design calculation quantifies the difference.

## Cancel the density component before the strong readout

The raw energy pattern includes the local chemical-potential response. A uniform change of energy origin per particle becomes a **nonuniform** potential when modulated. Postprocessing alone cannot prevent overdriving. In the rescaled basis below, $D=s_m N_{-m}$ with $s_m=\omega_{c,m}/(2\sqrt m)$. Write $d=A_{DD}$, $z=A_{HD}$ and $r=z/d$. A real contamination $\mu N_{-m}$ gives $r=\mu/s_m$ in the absence of any other charge projection. At m = 2 and P = 92, $s_m\simeq.0290J$, so even $3J$ gives $|r|\simeq104$. The energy patterns in the main budget must use a calibrated counterpotential. Under $H\mapsto H-\bar uD$ one has $r\mapsto r-u$. The exact Schur complement is invariant under this shift.

Here is a conservative calibration-inclusive alternative to the point budgets below. Assume a resolved charge line, density weight $d=1/4$ confined to that line, design velocities, the stated initial vacuum tower and an independently justified initial bound $|r|\le128$. At each m use five successive bounds $B=128,32,8,2,.5$. For each pilot measure the four patterns below but replace H by the current compensated pattern divided by B. Use only the charge frequency with $\ell=.10$. Infer $\widehat z,\widehat d$ in this scaled basis. Set $u=B\widehat z/\widehat d$ and add the onsite pattern $-\bar u s_m N_{-m}$ to the **unscaled** pattern, including its conjugate in the reverse drive. This needs coherent density and bond calibration. At the last pilot the charged descendant weight for the one-boson charge sector is at most $.3125/.5^2$, and the added density weight in a combined pattern at most one, giving leading charge probability at most .0225. This treats leading resonant probabilities only. Other transitions and nonlinear biases must satisfy the independent bounds below.

If each reconstructed pilot response has total absolute error at most .012, $|\delta d|\le.012$ and $|\delta z|\le(3/\sqrt2).012$ by the four-pattern matrix below. Hence the estimate of $r/B$ has error at most $(3/\sqrt2+1).012/(.25-.012)<.158$. Reserve .09 B for setting error and drift in the update. The new magnitude is less than B/4. After five steps $|r|\le.125$, requiring net density accuracy from $.00363J$ to $.00513J$ over the three harmonics. This includes phase error. An initial bound or control precision that cannot be justified invalidates the design.

For a simultaneous budget assume independent Gaussian block means of SD at most $.1J/\sqrt n$ conditional on each pilot history. With four balanced phases and the two pulse sizes, the quadrature variance per reconstructed response is at most $.1^2\,18\sum_a\omega_{a,m}^{-2}/(n\ell^2)$ in hopping units by the weights below. Set 4.5 standard errors to at most .010 per pilot response and reserve .002 for response bias. For the final two-line readout use $\ell=.25$, 4.5 standard errors at most .012 and reserve .003 for bias. The union risk over 60 pilot and 12 final responses is below .00049, conditional on all calibration assumptions. For the final per-response bound $e=.015$, $R=.125$, the exact remainder below implies
$$
 |\delta W|\le e(1+R^2+6R/\sqrt2)
 +e^2(3/\sqrt2+R)^2/(.25-e)<.0281.
$$
Thus the main contrast half-width is below .219 including .05 additional model uncertainty. Balanced blocks require 691,928,383,200 pilot preparations plus 121,126,693,200 final ones ([budget.py](budget.py), [output](budget.txt)). The cost is prohibitive. This example explicitly includes statistical charge nulling, but it assumes independent bounds on hardware drift, bias, linewidth and preparation. The smaller point budgets below exclude pilot costs and presume their stated residual. The neutral alternative would likewise require prior suppression of the charge drive, or a separate validated weak-drive strategy.

## From microscope shot noise to a confidence interval

**Raw blocks.** In one preparation measure the full site occupations, and in four independent ones the rotated population differences on disjoint sets of horizontal or vertical links starting on even or odd sites. One such block reconstructs one real energy observable. For example, for $`H`$ the first image gives the sum of $`U n_i(n_i-1)/2+V_i n_i`$ and the others supply each bond energy $`-J_{ij}X_{ij}`$, where the beam splitter phase is chosen so that the measured imbalance represents $`X_{ij}=e^{i\varphi_{ij}}b_i^\dagger b_j+{\rm h.c.}`$. The same data types give a quadrature of a complex pattern, using its real signed weights on sites and bonds. This requires number resolution over the occupied range. If $`b_l`$ is the real vector of all calibrated coefficients on image type $`l`$, and $`C_l`$ is the measured within-image covariance of its elementary counts, pair counts or imbalances, the per-block variance for independent images is

```math
\sigma^2=\sum_{l=1}^5 b_l^T C_l b_l .
```

In particular retain correlations of pairs and density on the same image, and all spatial correlations. For joint or drift-correlated blocks use their full covariance. The budget below assumes known upper limits from calibration on every setting, including driven states. An undriven variance alone need not bound a driven variance.

**Line calibration.** Use the eleven-leg design and a resolved two-line example. At each $`m=2,3,4`$ set $`\omega_{a,m}=2\pi m v_a/P`$, $`a=c,n`$. Use pulse length $`t_m=P/(.05m)`$ in $`1/J`$, or about 293, 195 and 146 ms respectively at the stated hopping. The charge and neutral lines complete 12 and 7 cycles, respectively, so each is at a zero of the other's rectangular pulse transform. Their negative-frequency images are also separated. This choice makes the weight calibration explicit. Noncommensurate frequencies, a split multiplet or finite linewidth require a calibrated line fit with its covariance. The pulse must fit within the coherence time, with off-band leakage bounded. The following shot counts are for two known frequencies per harmonic, after those tests.

Use the energy-valued density pattern $`D=\omega_{c,m}N_{-m}/(2\sqrt m)`$ so the ideal density moment is $`1/4`$. In this subsection $`A_{HN},A_{NN}`$ denote the entries **in this rescaled basis**. Rescaling the density does not change the Schur complement. With $`H`$ now denoting $`H_{-m}`$, use four patterns $`O_j=H,D,H+D,H+iD`$. In reverse use their actual adjoints, including the conjugated coefficient of $`D^\dagger`$. For every setting cycle the overall drive phase through $`\theta=0,\pi/2,\pi,3\pi/2`$ and average. Let $`l=g\omega_{a,m}t_m`$ and let $`u`$ be the positive-frequency spectral strength of a pattern at this line divided by $`\omega_{a,m}^2`$.

* For deposited energy, the leading signal is $`l^2\omega_{a,m}u`$. This follows from transition probability $`(g t_m)^2|\langle b|O_j|a\rangle|^2`$ multiplied by the transition energy and weighted by the population difference.
* A more sensitive option is to read the final dissipative quadrature $`(e^{i\theta} O_j-e^{-i\theta}O_j^\dagger)/(2i)`$ at these integer cycles. The leading signal is $`l\omega_{a,m}u`$. For a resonant transition the interaction-picture coherence is $`-ig t_m(p_a-p_b)e^{i\theta}(O_j)_{ba}`$. Contracting with the quadrature gives the stated magnitude and phase averaging removes terms proportional to $`e^{2i\theta}`$. Check the sign on a known charge line.

For readout power $`p=2,1`$ respectively divide by $`l^p\omega_{a,m}`$, subtracting the same no-drive background in each direction before differencing. Combine two sizes $`l=\ell,\ell/\sqrt2`$, $`\ell=.25`$, at each frequency by twice the small-size normalized response minus the large one. Phase averaging makes the normalized response even in $`l`$, so this removes its leading quadratic error. Verify residuals with still weaker pulses. Neither the extrapolation nor integer-cycle timing eliminates unknown systematics automatically.

**Covariance and nonlinear error.** For each pattern and line the linear weights of the four raw phase-averaged means (large forward, large reverse, small forward, small reverse) are

```math
\frac{(-1,1,2^{1+p/2},-2^{1+p/2})}{\ell^p\omega_{a,m}} .
```

A common baseline subtracted from $`k`$ independent settings adds $`\sigma_0^2{\bf1}{\bf1}^{T}/n_0`$ to their covariance for $`n_0`$ background blocks. This term cancels in the directional difference. For quadrature a common stored background can also be reweighted for each pattern and phase, with its contribution averaging to zero over the four phases. With distinct or drifting baselines include their coefficients explicitly in the linear map. Write $`R`$ for the entire operation from raw block means to the four signed responses $`u_H,u_D,u_+,u_i`$, including summation over the two frequencies and any baseline or deconvolution steps. Then $`\Sigma_u=R\Sigma_{\rm raw}R^T`$.

For $`y=(h,d,x,y_I)=(A_{HH},A_{NN},\operatorname{Re}A_{HN},\operatorname{Im}A_{HN})`$ use

```math
y=B u,\qquad
 B=\begin{pmatrix}1&0&0&0\\0&1&0&0\\
 -1/2&-1/2&1/2&0\\1/2&1/2&0&-1/2\end{pmatrix}.
```

The last sign follows from $`(1,i)^\dagger A(1,i)=h+d-2y_I`$. Put $`z=x+i y_I`$, $`r=z/d`$. The derivative and **exact** remainder are

```math
\begin{aligned}
 \delta W_{\rm lin} &= \delta h-2\operatorname{Re}(z^*\delta z)/d+|z|^2\delta d/d^2 ,\\
 \widehat W-W &= G\delta y-\frac{|\delta z-r\,\delta d|^2}{d+\delta d},\\
 G&=(1,|r|^2,-2\operatorname{Re}r,-2\operatorname{Im}r).
\end{aligned}
```

Propagate the complete covariance through $`B`$ and the rows $`G`$, including cross-harmonic blocks where present. A nearly zero charge denominator calls for rejection. For example the linearized variance of $`\widehat c`$ is $`16V_{44}+4V_{22}-16V_{24}`$ in terms of the projected covariance $`V`$. The negative remainder is a source of bias even for unbiased raw means.

For a design calculation take the vacuum boson plus Majorana, $`d=.25`$, and residual calibrated admixture $`r=.2+.1i`$. This gives peak individual leading excitation probability .0422. For equal independent per-setting blocks with SD bounded by $`\sigma`$ and $`n`$ blocks per setting summed over four balanced phases, $`\Sigma_u`$ at each harmonic is bounded in positive-semidefinite order by

```math
\frac{\sigma^2}{n}\frac{2(1+4\cdot2^p)}{\ell^{2p}}
  \sum_{a=c,n}\omega_{a,m}^{-2}\, I_4 .
```

Assume jointly Gaussian errors of the means for this planning calculation. For each of the two linearized contrasts $`\widehat c`$ and $`3\widehat W_3-2\widehat W_2-5\widehat c/12`$ use 2.58 standard errors. At each harmonic bound $`\delta d`$ and the two components of $`\delta z-r\delta d`$ by three of their own standard errors, say $`b_d,b_x,b_y`$. These eleven events hold simultaneously with at least 95% probability by the union bound (failure below .0441). Add $`(b_x^2+b_y^2)/(d-b_d)`$ times the absolute contrast weight at each harmonic when $`d>b_d`$. For application to unknown $`r,d`$ use bounds uniform on a separately calibrated range or invert the joint raw confidence set. The point design does not certify coverage at other nuisance values.

Reserve .05 additional error in $`\widehat c`$ for residual systematics, including gains, thermometry, edge corrections and line calibration. The maximum allowed $`(\sigma/J)/\sqrt n`$ is approximately $`4.096\,10^{-5}`$ for quadrature and $`7.450\,10^{-6}`$ for deposited energy. At 4,000 blocks **per setting** that would require block SD below about .00259 and .000471 in hopping units. These thresholds are demanding. At an illustrative calibrated upper SD of $`.1J`$, the costs including a 5% sample margin are

|readout|linear SE of $`\widehat c`$ in units $`(\sigma/J)/\sqrt n`$|blocks per setting|preparations|total half-width|
|---|---:|---:|---:|---:|
|final quadrature|1,316.4|6,259,164|3,192,173,640|.2435|
|deposited energy|7,236.7|189,165,744|96,474,529,440|.2435|

The count is $`3\times2\times(4\times2\times2+1)\times5n=510n`$ including one common background per harmonic and frequency. It excludes independent calibrations and diagnostic scans. These are sufficient conditional budgets for a balanced scheme. They scale quadratically with block SD. The example shows why straightforward local energy tomography can be impractical even with adequate spectral resolution.

## Lower-cost option if the neutral line is resolved

A different readout is possible in the **pure ground state** limit. It uses the same energy drive. Suppose a reversible adiabatic loading path connects a known site occupation pattern to a unique finite-strip ground state. Reverse the path after driving and count any mismatch with the initial pattern by microscopy. In the ideal mapping unitarity sends the orthogonal excited subspace into the complement of that pattern, regardless of phases picked up on return. [Léonard et al., Fig. 2](https://arxiv.org/pdf/2210.10919) used reverse preparation for two atoms in a flux lattice. The fidelity and scale needed here are further experimental requirements. A round trip without the drive alone cannot certify ground state preparation.

Require a separately resolved neutral line with negligible charge matrix element, a calibrated unit charge sector and no other overlapping lines. Check that density drive has negligible weight there and that the peak travels along the edge. If these tests fail, this shortcut is unavailable. The neutral moment then uses that line alone and its own contrast has predictions 0, .5 and 1 for the three controls above, where the last case has a second independent neutral bosonic stress mode. Return probability alone is insufficient for a thermal initial ensemble.

To quantify a conditional budget, model the mismatch probability as $`b+\eta l^2 u+O(l^4)`$ with calibrated false background $`b=.02`$ and gain $`\eta=.90`$. Require direction-independent baseline, calibrated response on the relevant excitations and small drift. Take $`\ell=.60`$ and use the same two-size extrapolation, phase cycling and directional difference. The leading forward probabilities at $`m=4`$ are .0200, .070625 and .12125. Treat the actual mismatch probability in every arm as bounded by .14, to be checked independently. The following conservative confidence calculation requires no Gaussian assumption.

For harmonic weights $`w`$, take the coefficient array $`C=w\otimes(-1,1,4,-4)/(\eta\ell^2)`$. With $`n`$ independent binary trials per setting, set $`v=.14(1-.14)\sum C_{ij}^2`$, $`B_*=\max |C_{ij}|`$. The Bernstein exponential-moment bound for centered Bernoulli variables of absolute weighted size at most $`B_*/n`$ and total variance at most $`v/n`$ gives half-width

```math
\sqrt{2v\log(80)/n}+B_*\log(80)/(3n)
```

simultaneously for the two contrasts with at least 95% coverage by a union bound. To see the constant, for a centered sum $`Z`$ put $`V=v/n`$ and $`a=B_* /(3n)`$. Expanding each independent exponential and using $`k!\ge 2\cdot 3^{k-2}`$ for $`k\ge2`$ gives $`\log E\exp(\pm t Z)\le V t^2/[2(1-at)]`$ for $`0<t<1/a`$. Use $`t=\sqrt{2u/V}/(1+a\sqrt{2u/V})`$, $`u=\log(80)`$ to bound each of the four tails by $`1/80`$.

For $`n=180{,}000`$ the statistical widths are .1953 and .1583. Including .05 systematic allowance in the central charge contrast gives .2453. This costs $`3(2\times2+1)n=2{,}700{,}000`$ preparations including baselines, plus independent calibration, charge, leakage and purity checks. The statistical bound controls fluctuations about the extrapolated means. Interpretation requires the total residual bias to fit the stated allowance, including pulse nonlinearities, preparation and readout errors. For instance, residual biases below .008 in each inferred moment suffice for the .05 allowance in the main contrast by the triangle inequality. The stated coverages condition on the calibration bounds. If estimated with finite risk, budget that risk separately in the confidence calculation. If linearity fails, reduce the drive and recalculate the budget. Neither budget establishes present-day many-body loading fidelity or available experimental throughput.

Finally check the assumptions behind Fourier quantization. If velocity varies appreciably at corners, infer the propagation time coordinate around the edge by pulse tracking. A common spatial variation can be removed by using uniform phase in travel time. With different profiles use resolved frequency bands and sector-specific matched patterns, or reject the extraction. Repeat the test at longer length with adequate width to control irrelevant operators and residual hybridization. A plateau near 1.5 consistent with the third harmonic and charge and chirality checks supports a gapless Majorana branch on the resolved scales. A resolved integer result excluding 1.5 under the same checks rules out that extra gapless branch in the window. Absence of signal from a narrow, hot or strongly hybridized strip does not exclude the phase at larger widths. The proposal complements [density-based edge spectroscopy](https://arxiv.org/abs/2306.01624) with a normalized energy sum sensitive to the neutral channel.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

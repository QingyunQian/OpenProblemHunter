# Thermal periodic nuclear electronic orbital relaxation with an independent-cell double-well test

Formal finite-temperature variational framework, force and stress expressions, and a finite-dimensional test of correlation stress in an array of independent cells sharing one strain.

Use the joint Mermin constrained search, subtract both noninteracting free energies once, and differentiate at stationarity in a fixed cell chart. In an array of independent cells sharing a common strain, with electron–proton interaction inside each cell and no intercell hopping, electrostatics or exchange, the product approximation predicts strain 0.08116 at temperature 0.5 versus 0.07817 from the joint anharmonic spectrum.

## Variational definition

Use a neutral Born–von Karman supercell and pull coordinates back by the cell matrix $`h`$ to a fixed fractional torus (unitary Jacobian factors for wavefunctions). Hold heavy centers at fractional coordinates $`s`$. Use fixed electron and proton numbers, each species with its own fermionic antisymmetry, and set $`k_B=1`$. The densities below are per fractional volume, so their integrals do not vary under cell changes. Include neutral periodic Coulomb conventions and heavy-center energy consistently, splitting any background constants only once.

For joint density matrix $`D`$ and fractional densities $`n=(n_e,n_p)`$ define

```math
F_T^h[n]=\inf_{D\mapsto n}
\{\mathrm{Tr}D(K_e^h+K_p^h+W^h)+T\mathrm{Tr}D\log D\}.
```

Here $`W`$ includes electron–electron, proton–proton and electron–proton interactions. Minimize $`F_T^h+\sum_a\int v_a^{h,s} n_a+E_{\rm heavy}`$ over both densities with no proton centroid pins. This is the structural Helmholtz potential $`\mathcal A`$. The Gibbs variational identity proves equivalence to the full canonical trace, including excited vibronic populations. The periodic thermodynamic value uses converged supercell free energies per primitive cell, allowing symmetry-breaking cells when required.

For orbital implementation define the two noninteracting constrained free energies $`F_{a,s,T}^h`$ by dropping interactions and using the single-species entropy. Define

```math
F_{xc,T}^h=F_T^h-\sum_a F_{a,s,T}^h-E_H^h[n].
```

The Hartree term uses both signed densities. Each species sees $`v_a+\delta(E_H+F_{xc,T})/\delta n_a`$ where representable. In a finite canonical computation obtain occupations by number-projected noninteracting partition sums and use their canonical entropy. Alternatively use grand-canonical Mermin functionals consistently with mean numbers and the Legendre transform, diagonalizing both effective Hamiltonians with Fermi occupations and separate chemical potentials. In that ensemble each ideal entropy is $`-\sum[f\log f+(1-f)\log(1-f)]`$ with spin orbitals and normalized wavevector weights. Do not replace canonical entropy by the independent-occupation formula in a small fixed-number cell. At fixed densities the missing entropy is $`-\partial_T F_{xc,T}`$, including interspecies correlations. Adding an extra proton phonon free energy for the same degrees of freedom would duplicate states.

## Differentiation and relaxation

For a scalar parameter $`u`$ of $`h,s`$, fixed temperature and numbers, the envelope derivative in the common chart is

```math
\partial_u\mathcal A=\mathrm{Tr}D_*\partial_u H^h+\partial_u E_{\rm heavy}.
```

This follows by differentiating the Gibbs trace cyclically. Equivalently take explicit derivatives of all functional terms at fixed minimizing densities, including metric dependence of kinetic energy, periodic electrostatics and explicit cell dependence of exchange-correlation. In a finite moving orbital basis differentiate the stationary Lagrangian: for each constraint $`C^\dagger S C=I`$ with multiplier $`\Lambda`$ in the convention $`-\mathrm{Tr}\Lambda(C^\dagger S C-I)`$ add $`-\mathrm{Tr}\Lambda C^\dagger(\partial_u S)C`$ to explicit matrix derivatives. Entropy cancels the occupation response against the orbital energies up to chemical potentials multiplying fixed number variations. Other moving quadratures and basis integrals still require explicit derivatives.

The Cartesian force is $`-h^{-T}\nabla_{s_A}\mathcal A`$. For $`h\mapsto(I+\epsilon)h`$ the tensile stress is $`\sigma=V^{-1}\mathrm{sym}[(\nabla_h\mathcal A)h^T]`$. Minimize $`\mathcal A+P V`$ to reach $`\sigma=-PI`$ and zero forces. At crossings compare the competing minimized branches. In a finite basis $`E_0-T\log\dim\mathcal H\le\mathcal A\le E_0`$ including heavy energy. Thus free energies converge uniformly to the ground-state functional and isolated unique structural minima on compact domains converge. At a degenerate minimum allow an ensemble. These limits can be taken before basis enlargement, without assuming a uniform thermal gap in the infinite crystal.

## Independent cells under a common strain

Use one spin-polarized electron and one quantum proton per repeating insulating cage, each in two localized orbitals, with no intercell hopping, electrostatics or exchange. Cells share only the prescribed strain. The proton wells are distinct positions within the cage. The two-level projection retains tunneling and is anharmonic, with no harmonic vibrational entropy. Let $`x`$ be a homogeneous axial strain at fixed transverse area, $`|x|\le0.2`$, with per-cell Hamiltonian in common energy units

```math
H(x)=6x^2-(1+x)X_p-1.6X_e+0.65 Z_e Z_p .
```

Changing the electronic site labeling reverses the coupling sign without changing the results. Occupation differences are the site-density variables. Put $`t=1+x`$, $`b=1.6`$, $`V_c=0.65`$. The product thermal Hartree equations have effective longitudinal fields $`V_c\langle Z_{\rm other}\rangle`$. Each absolute polarization is bounded by $`V_c`$ times the other polarization divided by its own tunneling. Since $`V_c^2<bt`$, both vanish at the unique self-consistent minimum. The product free energy is therefore

```math
6x^2-T\log[4\cosh(t/T)\cosh(b/T)].
```

The correlated benchmark diagonalizes the joint electron–nuclear problem. Resolving $`X_e X_p=\pm1`$ gives levels $`\pm R_\pm`$ apart from elasticity, $`R_\pm=\sqrt{(t\pm b)^2+V_c^2}`$. The exact free energy is

```math
6x^2-T\log[2\cosh(R_+/T)+2\cosh(R_-/T)].
```

The difference of these two minimized electronic and nuclear contributions at zero density imbalance supplies the exact residual functional value along this symmetric structural path. It changes the stress even though the two site densities agree. At zero temperature replace the two logarithmic terms including their negative prefactors by $`-t-b`$ and $`-R_+`$ respectively.

Differentiate and solve at zero pressure. The roots are unique: level slopes have magnitude at most one, curvature bounded by $`1/V_c`$, and the exact ground-to-excited gap is at least 1.3 throughout (the difference $`R_+-R_-`$ increases with $`t`$). The thermal slope variance divided by $`T`$ is bounded by $`12e^{-1.3/T}/T`$, using the squared deviation from the ground slope. Hence the elastic curvature 12 dominates. The product term has curvature correction $`\mathrm{sech}^2(t/T)/T\le1/t`$. At either boundary the elastic force dominates as well.

| temperature | product strain | correlated strain |
|---:|---:|---:|
|0|0.083333|0.080987|
|0.25|0.083305|0.080927|
|0.5|0.081156|0.078172|
|1|0.065651|0.062726|
|2|0.039802|0.038809|

The sign and magnitude of the thermal change can thus be checked without fitting a frequency or an entropy. The high-temperature rows refer to the retained model spectrum, requiring omitted orbitals to be correspondingly higher for a material interpretation.

## Fixed-density correlation stress and an error bound

The table is a test of an explicit functional derivative. For fixed strain and doublet occupations with site imbalances $`z_e,z_p`$, let $`G_T(u_e,u_p)`$ be the two-particle free energy without elasticity, adding $`u_e Z_e+u_p Z_p`$. On this finite space, at $`T>0`$ the constrained value is
```math
 F_T(z_e,z_p)=\sup_{u_e,u_p}\{G_T(u_e,u_p)-u_e z_e-u_p z_p\}.
```
Indeed the unconstrained minimum gives a lower bound for every multiplier. For interior imbalances there is a strictly feasible positive density matrix (take a product of diagonal states). The minimizer is full rank since mixing in this state at a zero eigenvalue has entropy gain of order $`-\epsilon\log\epsilon`$. The stationarity equations then give a Gibbs state with those multipliers, attaining the bound. At zero imbalance the optimizing multipliers are zero by joint spin flip. Both one-species constrained minima also use zero multipliers. The Hartree density product and its strain derivative vanish there. The difference of the displayed free energies is therefore a correlation term at *fixed* densities, with strain derivative
```math
 \partial_x F_{xc,T}(0,0)=
 \tanh(t/T)-\frac{\sum_{\pm}(t\pm b)\sinh(R_\pm/T)/R_\pm}
 {\sum_{\pm}\cosh(R_\pm/T)}.
```
Its zero-temperature limit is $`1-(t+b)/R_+>0`$. Density agreement does not certify stress agreement.

There is also a stability check for the table. Since $`\max_{T>0}e^{-1.3/T}/T=1/(1.3e)`$, the correlated free energy has curvature at least $`c=12-1/0.65-12/(1.3e)>7`$ throughout. For any differentiable approximation on this strain interval with uniform slope error $`\delta`$, every constrained minimizing strain differs from the exact one by at most $`\delta/c`$. Use the sign of the derivative toward the exact minimizer and integrate the lower curvature bound between them. This gives a tolerance test for an approximate correlation stress in the doublet model.

The doublet calculation tests a projected model only. What remains open is a usable thermal exchange-correlation approximation for periodic NEO-DFT, an actual finite-temperature periodic NEO-DFT calculation and comparison against an anharmonic quantum-nuclear benchmark for a hydrogen-rich solid.

## Context and sources

The starting point is the ground-state periodic unconstrained NEO work on hydrides and ice. I apply Mermin's thermal variational principle to both species, including the correlation entropy, and give an analytic strain benchmark with a computable thermal error. No previous Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3051) · [arXiv 2603.06906](https://arxiv.org/abs/2603.06906)

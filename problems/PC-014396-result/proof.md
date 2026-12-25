# An orbital crossing at matched static screening in a model of local gate resonators

Possibility result in an idealized dimer array with one lossless lumped oscillator per cell and a prescribed ferromagnetic Ising exchange. Determining the correlated electronic phase in a graphite-gated device remains open.

Changing only the mode inertia changes the ground-state orbital preference at fixed static kernel. The boundary $`h_c=[e(t_+)-e(t_-)]/2`$ is a one-cell crossing independent of $`J`$. The exchange favors uniformity. Disjoint all-level bounds imply opposite signs of orbital polarization at the same bias, stable to bounded intercell perturbations of sufficiently small norm per cell. A fixed number of local resonators gives a vanishing energy density shift.

## A matched pair of devices

Take an insulating two-dimensional array of electronic dimers in a van der Waals layer, one electron per dimer. Two conserved orbital flavors $`s_i=\pm1`$ have different hopping $`t_s`$ between the two centers. In the singly occupied sector the imbalance and hopping are Pauli matrices $`Z_i,X_i`$. Give the orbitals ferromagnetic exchange $`-J\sum_{\langle ij\rangle}s_i s_j`$ ($`J>0`$) on a connected lattice, and bias $`-h\sum_i s_i`$. This Ising limit describes orbital order with two competing polarized sectors. Flavor itself does not alter the electrostatic form factors. All static interactions and bias below refer to the same screened device.

In this idealization represent a patterned conducting gate by local resonators. Divide the conductor into identical finite patches with an antisymmetric standing charge mode per cell, its electric potential opposite at the two sites of a dimer. Use the lumped charge $`Q_i`$ of that mode, conjugate flux $`P_i`$, effective capacitance $`C`$ and kinetic inductance $`L`$. A differential charge induces equilibrium mode charge $`qZ_i`$. The remaining local Hamiltonian is

```math
H_s=-t_sX+\frac{P^2}{2L}+\frac{(Q-qZ)^2}{2C},\qquad [Q,P]=i .
```

This is a single-mode approximation for each patterned plasmon, with negligible interpatch coupling. A zero overlap geometry has $`q=0`$. Both devices have the same $`C,q`$ and screened electronic Hamiltonian. Compare different inductive loads on identical patches, idealized as a variation of $`L`$ alone. Set $`\hbar=1`$, $`\Omega=1/\sqrt{LC}`$ and $`E_p=q^2/(2C)`$. The square includes the electrostatic counterterm. For any static test imbalance the minimum is independent of $`L`$. More generally elimination of $`Q`$ at imaginary frequency $`\nu`$ gives the extra coefficient

```math
E_p\,\frac{\nu^2}{\nu^2+\Omega^2}|Z(\nu)|^2
```

in an orthonormal Fourier convention. Thus the zero-frequency matching holds as a kernel identity. There is no density change, and at $`t_s>0`$ joint inversion of the oscillator and $`Z`$ gives zero mean imbalance in the local ground state (uniqueness follows from positivity improving imaginary-time evolution with spin flips). At $`q=0`$ the charge transition has gap $`2t_s`$ and the matrix element of $`Z`$ between its bonding and antibonding states is one. The nonzero overlap term linearly mixes this transition and the standing mode.

## An all-level bound

Subtract the common zero point $`\Omega/2`$. With $`t=0`$ the lowest doublet consists of spin-up and spin-down with oscillator ground states centered at $`\pm q`$. Their oscillator overlap is

```math
f=\exp(-L\Omega q^2)=\exp(-2E_p/\Omega).
```

The compression of the hopping has eigenvalues $`\pm tf`$. In the complementary subspace the energy is at least $`\Omega-t`$ and the coupling block has norm at most $`t`$. For $`0<t<\Omega`$ the exact local ground energy satisfies

```math
-tf-t^2/(\Omega-t)\le e(t,\Omega)\le -tf .
```

The upper bound is variational. For the lower bound, writing the two component norms as $`a,b`$, bound the quadratic form below by $`-tf a^2+(\Omega-t)b^2-2tab`$ and complete the square. In particular this estimate does not truncate an oscillator in the strongly displaced regime.

For fixed orbitals the sites factor. Every disagreeing bond costs $`2J`$ and the onsite preference is uniform. The exact boundary is $`h_c=(e(t_+,\Omega)-e(t_-,\Omega))/2`$, with the plus sector selected above it. Both uniform sectors coexist at equality. This is an exact first-order crossing on every connected finite array and in the bulk ground-energy density.

## Explicit separation

In a common energy unit take $`E_p=1`$, $`t_+=0.04`$, $`t_-=0.01`$ and $`h=-0.006`$. At $`\Omega=1`$ the bounds place $`h_c`$ inside $`(-0.00287,-0.00197)`$, so minus wins. At $`\Omega=10`$ they put it inside $`(-0.01237,-0.01227)`$, so plus wins. This is an equilibrium effect of fluctuating rather than static screening. Changing the common zero point cannot affect the test. At $`q=0`$ the two thresholds coincide at $`-0.015`$.

The patch density matters. With only $`m`$ resonators of this local type in $`N`$ cells and the other sites bare, the change of each local ground energy after zero-point subtraction is bounded by $`2\max_s t_s`$ between devices (the positive square oscillator minus its ground energy is nonnegative and the hopping is bounded). Minimizing over configurations preserves the bound $`2m\max_s t_s/N`$ on the energy density shift. A single extended mode with volume-dependent coupling requires a separate analysis.

## A perturbation test for the sign

The unperturbed boundary contains no $`J`$. Exchange only favors aligned flavors. It is useful to ask what survives if the flavors are no longer exactly conserved. In a sample of $`N`$ cells let $`s_*`$ be the winning sign and $`D=\sum_i(1-s_*s_i)/2`$ the number operator for opposite flavors. In every sector each wrong sign costs $`2\delta`$ with $`\delta=|h-h_c|`$, apart from nonnegative wall and excitation energies. Hence $`H-E_0\ge2\delta D`$ as an operator. Add a bounded Hermitian interaction $`W`$ with $`\|W\|\le N\epsilon`$, allowing flavor flips. The unperturbed ground state gives a trial upper bound $`E_0+N\epsilon`$, while the perturbed minimizer gives a lower bound $`E_0+2\delta\langle D\rangle-N\epsilon`$. Consequently
```math
 s_* N^{-1}\sum_i\langle s_i\rangle\ge 1-2\epsilon/\delta .
```
The printed enclosures give $`\delta>0.00313`$ for both devices. At $`\epsilon\le0.001`$ the signed magnetization exceeds 0.36 in each. For instance the common perturbation $`-K\sum_{\langle ij\rangle}\tau_i^x\tau_j^x`$ in orbital flavor, $`s_i=\tau_i^z`$, satisfies the norm budget for $`|K|\le0.0005`$ on the periodic square lattice. It leaves the static electrostatic kernel unchanged. This proves robustness of opposite signs away from coexistence, without asserting persistence or location of a sharp transition after mixing.

## Context and sources

[Schuler, De Bernardis, Läuchli and Rabl, The Vacua of Dipolar Cavity Quantum Electrodynamics](https://arxiv.org/abs/2004.13738v4), Eq. (6), its transverse field and Appendix B, already obtain the dipole tunnelling reduction $`\exp[-g^2/(2\omega_c^2)]`$ with static electrostatics retained. In the one-dipole convention $`\omega_c=\Omega`$, $`g=2\sqrt{E_p\Omega}`$ up to sign, the factor is precisely $`f`$ above. The comparison here uses that known overlap for two flavors at equal static kernel, supplies two-sided energy bounds and makes the mode density and stability of the sign explicit.

Work on graphite-gate cavities establishes the electromagnetic setting, and fluctuation engineering is a broader proposal. Here the comparison is an explicit many-body example with identical full static kernel and a bound including all virtual plasmon occupations. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14396) · [arXiv 2403.19745](https://arxiv.org/abs/2403.19745) · [arXiv 2604.08666](https://arxiv.org/abs/2604.08666)

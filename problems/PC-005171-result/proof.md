# Thermal order and two inequivalent vortex gases with one shared dipole symmetry

Infrared obstructions at nonzero temperature, dimensional sharpness in the phase theory, and the compact two-dimensional defect content. An explicit local phase model separates the transitions.

Relative order requires $`d>2`$ and single-particle order requires $`d>4`$. In two dimensions the ordinary logarithmic charge is $`m_1-m_2`$, with unit minimum even for exchange-symmetric species. The elementary common-gradient windings are locked between species and can supply a distinct dipolar KT mechanism. A common ordinary vortex cannot drive either transition by logarithmic unbinding.

## The generator matters

Let $`Q_f=\sum_x f_x(n_{1x}+n_{2x})`$ and $`R_f=\sum_x f_x n_{1x}`$. A local, number-conserving move has occupation changes $`\delta n_{ax}`$. For a total dipole-conserving move,

```math
\sum_{a,x} e^{ikx}\delta n_{ax}=O(|k|^2),\qquad
\sum_x e^{ikx}\delta n_{1x}=O(|k|).
```

Here $`kx`$ denotes a dot product. Taylor expand about any site of the support. The second estimate need not improve, since opposite species can hop in opposite directions. Consequently the thermal double commutators with the Hamiltonian per volume have upper bounds $`C|k|^4`$ and $`C'|k|^2`$ respectively. Indeed the second commutator multiplies each transition by its squared change. This argument assumes finite range, bounded local transitions with a finite density of terms or summable thermal absolute matrix element bounds, and enough local moments for the tested fields. It works for occupation cutoffs and polynomial hopping with these uniform bounds. Use lattice momenta with locally unwrapped displacements in periodic boxes.

The charge of $`b_1 b_2^\dagger`$ under $`Q`$ is zero. Use $`R`$ for this observable. Each $`b_a`$ is charged under $`Q`$. With a source $`h`$ selecting order $`m`$, the thermal Bogoliubov inequality therefore implies

```math
C_0\ \ge\ T |m|^2\int_{|k|<\Lambda}\frac{d^dk}{(2\pi)^d}\frac{1}{C_s |k|^{2s}+C_h |h|},
\qquad s=1\ {\rm or}\ 2
```

in units $`k_B=1`$. To see the normalization, use the unnormalized generator at $`k`$ and the order field at opposite momentum divided by $`\sqrt V`$. The commutator has expectation of magnitude $`\sqrt V |m|`$, the denominator is at most $`V`$ times the displayed denominator, and the momentum average of the symmetrized field norm is local by Parseval. The symmetry-breaking source contributes at most a constant times $`V|h|`$. Take volume first. In a clustering ordered phase a nonzero limiting two-point constant gives precisely such order after phase selection. Equivalently decompose translation-invariant Gibbs states into extremal phases for the uniform order. The integral diverges for $`d\le 2s`$, including equality. In an exactly tilt-averaged ensemble a separated single-particle correlator can even vanish identically, since it picks up a phase under the common linear ramp. Any allowed single-particle order refers to selected sectors.

## Thermal size dependence independent of equal species parameters

Use the unimodular compact coordinates $`\theta=\theta_2`$, $`\phi=\theta_1-\theta_2`$. In a regular inversion-symmetric elastic phase the static kernel has leading entries $`\kappa k^4,\ J k^2+O(k^4)`$ and a mixed entry $`O(k^4)`$ in this basis. The common tilt forbids a common first-gradient stiffness. Inverting gives the leading classical zero-frequency covariance $`T/(\kappa k^4)`$ for either species and $`T/(J k^2)`$ for the relative field. Gapped Matsubara modes do not modify these divergences. Direction-dependent coefficients bounded above and below give the same powers.

For a vertex correlator write its harmonic exponent as the half variance of the difference. The leading expressions are $`(T/J)I_1`$ and $`(T/\kappa)I_2`$ with

```math
I_s=\int_{1/L<|k|<\Lambda}\frac{1-\cos(k\cdot r)}{|k|^{2s}}\frac{d^dk}{(2\pi)^d}.
```

For $`1\ll r\ll L`$ split at $`1/r`$ and use the quadratic small-argument numerator and angular averaging. Up to positive constants the results are

| dimension | relative | single |
|---|---|---|
| 1 | $`r`$ | $`r^2L`$ |
| 2 | $`\log r`$ | $`r^2\log(L/r)`$ |
| 3 | bounded | $`r`$ |
| 4 | bounded | $`\log r`$ |
| higher | bounded | bounded |

At the two logarithmic lower critical dimensions the coefficients in $`I_s`$ are $`1/(2\pi)`$ and $`1/(8\pi^2)`$ respectively. In two dimensions the singular single-particle term is $`r^2\log(L/r)/(8\pi)`$. These are spin-wave estimates, not predictions of an ordered compact phase below its lower critical dimension. Conversely the convergent integrals give nonzero limiting vertex correlations in the Gaussian theory with fixed slope and ultraviolet cutoff. This establishes sharpness at the phase-theory level, with no assertion that every short-range Hamiltonian above the critical dimension orders.

## Integer charges, including the easily missed odd sector

Take isotropic long-distance energy

```math
\frac12\int d^2x\,[J|\nabla\phi|^2+\kappa\sum_{ij}(\partial_i\partial_j\theta)^2+\cdots].
```

The dots can include a positive second-derivative form on both phases. The ordinary winding vector is $`(m_1,m_2)\in\mathbb Z^2`$. On a circle the Schwarz inequality fixes the minimum leading gradient cost, attained by angular phases. Outside the core a Hessian of an angular phase is $`O(r^{-2})`$, so

```math
E=\pi J(m_1-m_2)^2\log(L/a)+O(1).
```

Adding $`(m,m)`$ costs finite infrared energy. In the symmetric coordinate $`(\theta_1+\theta_2)/2`$, a unit relative vortex carries half-integer common winding. Removing those sectors would give an erroneous factor four in the KT criterion. Common vortices can screen common winding but cannot screen the integer difference. Thus relative vortices admit ordinary KT unbinding, with renormalized $`J_R/T=2/\pi`$ at a continuous unit-charge KT transition. Below it the relative power-law exponent is $`T/(2\pi J_R)`$. Common ordinary vortices have no such binding energy.

## A second compact sector

On a unit lattice define bond angles $`\chi_{ai}=\Delta_i\theta_a\bmod 2\pi`$. Encircling a defect these can themselves have vector winding $`p_a\in\mathbb Z^2`$. These charges are distinct from $`m_a`$. For a positive relative cosine $`J\sum_i(1-\cos(\chi_{1i}-\chi_{2i}))`$ and positive stiffness for gradients of both sets of bond angles, an unscreened difference $`p_{1i}-p_{2i}\ne0`$ requires a sine-Gordon string. Indeed along a large circle in arc length $`l`$ put $`w=\chi_{1i}-\chi_{2i}`$. The line energy is bounded below by

```math
\int [K_* (\partial_l w)^2/2+J(1-\cos w)]dl
\ge 8\sqrt{K_*J}\,|p_{1i}-p_{2i}|.
```

Use the arithmetic-geometric mean inequality and integrate over a winding. Integrating over radius gives linear confinement in this smooth locked regime. This estimate is for a lifted angular texture away from cores, not a bare string tension valid through a disordering transition.

For $`p_1=p_2=p`$ both species may take the same phase $`(p\cdot x)\arg x`$ on lattice sites. Crossing its cut adds an integer multiple of $`2\pi`$. Its gradient winds by $`2\pi p`$ and its Hessian away from the cut is $`O(|p|/r)`$, giving a logarithmic upper cost. The angular Dirichlet bound on each compact gradient gives a logarithmic lower cost when the dipole stiffness is positive. Ordinary vortices cannot change these asymptotic gradient windings. Common gradient vortices can therefore have a KT transition in dipolar correlations even where single-particle coherence is absent. Their stiffness must be measured with gradient twists, not ordinary helicity. The two scales need not coincide.

## A limit distinguishing what is universal

An explicit periodic local phase energy is

```math
-J\sum_{xi}\cos\Delta_i(\theta_1-\theta_2)
-\sum_{xij}K_{ij}\cos(\Delta_i\Delta_j\theta_2).
```

Independent constant shifts and the common tilt are exact symmetries. Add positive on-site charging energies in the dual coordinates to obtain the linear and quadratic harmonic branches. In the classical thermal model the integer coordinate change has unit Jacobian and **exactly** factors the partition function into an ordinary XY system and a compact dipole XY system. The former has the usual relative KT transition. For the latter one can use the couplings of the dipole XY study linked below, with its evidence of gradient KT behavior. Rescaling all $`K_{ij}`$ rescales that subsystem's temperature axis without moving the relative transition. The confinement estimate above applies to the more general two-stiffness case. In the factored limit one analyzes the two factors directly. Neither a universal number of resolved transitions nor an ordering of their temperatures can be read off from the two zero-temperature dispersions.

## Context and sources

Wang, Chen and Ye obtain the hybrid modes. Kapustin and Spodyneiko supply the higher-moment symmetry obstruction. The compact gradient mechanism in one component is studied in arXiv:2606.25340. Here I determine the charge lattice, confinement test, thermal correlators and a separated limit for the shared symmetry. No earlier Commons answer found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5171) · [arXiv 2412.10280](https://arxiv.org/abs/2412.10280) · [arXiv 2208.09056](https://arxiv.org/abs/2208.09056) · [arXiv 2606.25340](https://arxiv.org/abs/2606.25340)

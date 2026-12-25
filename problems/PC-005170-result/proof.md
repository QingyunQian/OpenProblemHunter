# A stable infrared shared dipole in a two-species rod liquid and its failure in the condensate

Zero-temperature perturbative RG in two specified phases. The positive example is a one-dimensional crystal with a two-site primitive cell, integer species fillings per cell, gapped cell charges and a gapless polarization mode.

Ordinary hopping produces a relevant common-gradient stiffness at the hybrid condensate. In the second model the physical shared dipole, up to a fixed background, counts mobile rods. At filling $`23/100`$ the exact Gaussian parameter is $`K=961/10000`$. Every local vertex changing dipole has dimension at least $`2500/961>2`$, while all potentially relevant neutral locking vertices are incommensurate. The stability window has nonzero width.

## Near the hybrid condensate

Take the regular ordered Gaussian regime in three spatial dimensions. Denote the common and relative phases by $`\theta`$ and $`\varphi`$ with $`\theta_{1,2}=\theta\pm\varphi/2`$. The common mode has kernel $`\chi\omega^2+\kappa k^4`$ and the relative one has a nonzero $`k^2`$ stiffness. A real nearest-neighbor hopping of species $`a`$ contributes $`-2t_a n_a\cos(\Delta_i\theta_a)`$ at tree level. The constant is immaterial. Expanding about a stable uniform minimum gives a term $`\rho_{ij}\partial_i\theta\partial_j\theta/2`$ generically linear in the hopping. Integrating out the statically stiff relative gradient corrects that coefficient at second order in small mixing. The common field dimension is $`(d-2)/2`$ at $`z=2`$, so $`(\nabla\theta)^2`$ has dimension $`d`$ and eigenvalue $`+2`$. Thus the common dispersion crosses over to linear below $`k\sim\sqrt{\rho/\kappa}`$ for positive isotropic $`\rho`$. A negative curvature indicates instability of the chosen minimum. Current biases can also shift the preferred wave vector. The symmetry does not recover generically in this phase. A stable counter-regime needs a different scaling field for the hopping.

## Embedding a conserved dipole gas

Take a one-dimensional lattice with sites $`3j,3j+1`$ in cell $`j`$. Each site has hard-core occupations for each of two distinguishable boson species, with simultaneous occupation by opposite species permitted. At one particle of each species per cell retain

```math
|0\rangle_j=|L_1 L_2\rangle,\qquad
|1\rangle_j=(|R_1 L_2\rangle+|L_1 R_2\rangle)/\sqrt2 .
```

Penalize the orthogonal complement by $`U`$. The projector commutes with both global numbers and the physical total dipole, as the two summands in the second state have identical moment. Define $`m_j=|1\rangle_j\langle1|`$, $`s_j^+=|1\rangle_j\langle0|`$, extended by zero. On this subspace

```math
P=P_{\rm bg}+\sum_j m_j,\qquad P_{\rm bg}=\sum_j6j.
```

Use an open chain for this equality and take the bulk limit. Thus the common linear transformation acts nontrivially on the gapless particles. It is not an identity resulting from projecting all local charges to fixed sites. For either species the projected rightward intracell hopping is $`s_j^+/\sqrt2`$.

Exclude two occupied cells at distances one through three by a large positive interaction $`U'\sum_{j,r=1}^3m_jm_{j+r}`$. In the low manifold use

```math
H=-t\sum_j{\cal P}(s_{j+1}^+s_j^-+\mathrm{h.c.}){\cal P}-\mu\sum_jm_j .
```

Here the projectors on each hop need check only the exclusion neighborhood of its endpoints before and after the move. Equivalently use their local implementation and choose $`U,U'`$ much larger than $`t,|\mu|`$. The allowed subspace is then invariant and the low theory is exact there. Violations cost a large energy, as repairing a local violation by emptying involved cells changes only boundedly many local terms. This defines a finite-range two-species Hamiltonian. Fixing the species totals leaves the dipole density tunable by $`\mu`$, a uniform sublattice bias.

## Exact stiffness

For $`M`$ rods with positions $`x_1<\ldots<x_M`$ in $`L`$ cells, $`y_i=x_i-3(i-1)`$ maps the hopping graph one-to-one to point hard cores on $`L-3(M-1)`$ sites. Legal hops and amplitudes agree, including the boundaries. Jordan-Wigner fermions give, for $`\nu=M/L,\ f=1-3\nu`$,

```math
e(\nu)=-\frac{2tf}{\pi}\sin(\pi\nu/f),\quad
v=\frac{2t}{f}\sin(\pi\nu/f),\quad
e''=\frac{2\pi t}{f^3}\sin(\pi\nu/f).
```

The velocity follows by matching the first open-chain particle-hole gap $`\pi v/L`$ to the squeezed length. The compressibility relation $`e''=\pi v/K`$ gives $`K=f^2`$. The first formula omits the chemical term, so choose $`\mu=e'(\nu)`$. At $`\nu=0.23`$ the squeezed filling is $`23/31`$ and the velocity is nonzero.

## All local symmetry-breaking operators

Normalize the compact Luttinger fields by $`m(x)=\nu-\partial_x\phi/\pi+\cdots`$ and use the Hamiltonian $`v\int [K(\partial_x\vartheta)^2+K^{-1}(\partial_x\phi)^2]dx/(2\pi)`$. A local bosonic vertex changing the rod count by $`p`$ has the form

```math
e^{ip\vartheta+2il(\phi-\pi\nu x)},\qquad p,l\in\mathbb Z,\qquad
\Delta_{p,l}=\frac{p^2}{4K}+l^2 K .
```

This follows by the Gaussian logarithmic variances $`K^{-1}\ln r`$ and $`K\ln r`$ respectively. The integer charge follows from the microscopic moment unit. The integer density harmonics follow from invariance under relabeling the ordered rods by one. A fractional endpoint with a string is not a local perturbation. Derivatives increase the scaling dimension. All terms with $`p\ne0`$, including ordinary single-species intracell hopping with $`|p|=1`$, are irrelevant when $`K<1/8`$. No discrete remnant forbidding single creation was imposed.

For $`p=0`$ a locking potential requires $`l\nu`$ integral by lattice translations. At the example point even $`|l|\ge5`$ gives dimension at least $`2.4025`$. The four lower harmonics all have nonzero momentum. These strict margins persist on an open interval with $`2/25<K<1/8`$ and no rational of denominator at most four. Small bias shifts of the density and marginal changes of velocity or stiffness are allowed. Weak inversion breaking can give a current bias or unequal chiral velocities. Completing the gradient terms or translating a preferred phase slope cannot generate a more relevant charged vertex. Neutral forward terms preserve the emergent symmetry. Products of perturbations add integer charges and harmonics and obey the same tests, including the neutral channel.

Weak intercell ordinary hops can leave the manifold. At energies well below the charge and exclusion gaps their virtual processes give local or rapidly decaying interactions in the same algebra. Each finite-support process returning to the manifold changes the total position by precisely its net change of $`M`$, since both species counts per cell have been restored. Hence the above test includes those generated terms. This is the perturbative low-energy meaning of generic stability. The gapless fixed point has the shared moment generator even when the bare Hamiltonian has only species numbers and cell translations. As in other emergent-number liquids, short-distance operator matching and finite-frequency relaxation need not respect the emergent conservation law.

## Context and sources

I combine the constrained XX chain method of Alcaraz and Bariev, the floating-phase and emergent-number mechanisms studied in arXiv:1104.2603 and 2305.01746, and a two-species embedding. Related emergent dipole physics occurs in paired ladders (arXiv:2407.21019). Here the generator is the original total-position moment on the low manifold and either species' ordinary intracell hop breaks it by one. No earlier Commons answer found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5170) · [arXiv 2412.10280](https://arxiv.org/abs/2412.10280) · [arXiv cond-mat/9904042](https://arxiv.org/abs/cond-mat/9904042) · [arXiv 1104.2603](https://arxiv.org/abs/1104.2603) · [arXiv 2305.01746](https://arxiv.org/abs/2305.01746) · [arXiv 2407.21019](https://arxiv.org/abs/2407.21019)

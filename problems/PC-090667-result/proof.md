# A volume-order commutator bound for Coulomb interactions and pair-channel probes on the sphere

A uniform operator estimate for the physical spherical Coulomb Hamiltonian and the two-body perturbations in milestone 1. It bounds neutral spectral weight and constrains possible gap stability along interpolations.

For any fixed finite combination $`W`$ of pair channels, $`\|\mathrm{ad}_W^k H_C\|\le C_k(Q+1)`$ for every fixed $`k\ge1`$, on the entire fermionic Fock space. In particular a uniform neutral gap forces extensive or smaller variance and fidelity susceptibility in the $`V_3`$ direction. A gap closing criterion follows from the converse inequality.

## Conventions

Let $`R=\sqrt{Q/2}`$, $`d=Q+1`$, with finite small fluxes absorbed in constants. Use physical points $`x`$ on the sphere and chord distance. Spin $`S=Q/2`$ coherent vectors $`|x\rangle`$ resolve the identity in $`d\mu(x)=d\,dA(x)/(4\pi R^2)`$. This follows from rotation averaging and trace. Denote their annihilators by $`c_x`$ and $`n_x=c_x^\dagger c_x`$; both have norm at most one. The overlap has magnitude

```math
|\langle x|y\rangle|=(1-|x-y|^2/(4R^2))^{Q/2}\le e^{-|x-y|^2/4}.
```

The projected Coulomb interaction in the question is

```math
H_C=\tfrac12\int\!\!\int\frac{n_x n_y-\langle x|y\rangle c_x^\dagger c_y}{|x-y|}\,d\mu(x)d\mu(y).
```

Indeed the subtracted term is the CAR contraction and the resulting normally ordered expression is precisely the projected pair multiplication operator. Normalized position evaluation on the lowest Landau level is a coherent vector, as is seen at the north pole in the spinor monomial basis and then by rotation (choose the coherent-state convention accordingly).

Write $`W=\sum_{m\in F} b_m\sum_{i<j}P_{ij}^{(m)}`$ for fixed finite odd indices and uniformly bounded real coefficients. Set $`D=[W,\cdot]`$.

## Local kernels on full Fock space

Use normal ordered kernels of each particle degree, in the following definite convention. For an operator on the antisymmetric $`p`$-particle space take its matrix elements between antisymmetrized products of $`p`$ coherent vectors, and insert the coherent resolutions on all external legs in its normal ordered second quantization. Factorials in this convention are bounded constants for fixed $`p`$. These canonical kernels depend linearly on the Fock operator: recover each coefficient in order from the restriction to $`p`$ particles after subtracting all lower degrees. This avoids inferring vanishing of a particular integrand from an overcomplete expansion.

The kernels of $`W`$ decay as $`C\exp(-c\,{\rm diam}^2)`$ in their four external points. Indeed resolve a spin $`Q-m`$ projector by its rotated highest vectors, with measure $`(2Q-2m+1)dA/(4\pi R^2)`$. At the pole every summand has the two orbital deficits adding to $`m`$. The modulus of the overlap with a one-body orbital of fixed deficit $`j`$ at center $`z`$ is

```math
\binom Qj^{1/2}\left(\frac{|x-z|}{2R}\right)^j
\left(1-\frac{|x-z|^2}{4R^2}\right)^{(Q-j)/2}.
```

This is bounded by $`C_j e^{-c_j|x-z|^2}`$. Integrate the four factors over $`z`$, using that the area of a chord ball of radius $`s\le2R`$ is $`\pi s^2`$.

For every fixed $`k\ge1`$ each canonical kernel $`K_k(x;\mathbf u)`$ of $`D^k n_x`$ is bounded by

```math
C_k\exp[-c_k {\rm diam}(\{x\}\cup\mathbf u)^2].
```

Here $`\mathbf u`$ lists all its external arguments. To verify the induction start with the one-body kernel of $`n_x`$. In the commutator of two normal ordered even words the zero-contraction terms cancel. Every remaining term joins the two clusters by at least one coherent overlap. To return to canonical matrix elements sandwich the coefficient between antisymmetrized coherent products; the extra legs give more Gaussian overlaps. A connected finite graph of these Gaussian factors has the asserted decay after integrating internal variables: retain half its exponent to bound the squared diameter by paths, and use a spanning tree for the other half, successively integrating leaves toward a fixed external root. The degree is at most $`k+1`$ and no scalar term arises since all operators kill the vacuum. This proves the claim, also giving $`\|D^k n_x\|\le C_k`$. The same contraction argument bounds $`\|D^k(c_x^\dagger c_y)\|`$ uniformly even without decay in $`x-y`$, since attachments to either original point cost bounded integrals.

## Two vanishing moments and the long-range endpoint

For every affine function $`a`$ in the three ambient Cartesian coordinates,

```math
\int a(x)K_k(x;\mathbf u)d\mu(x)=0,\qquad k\ge1 .
```

Indeed the smeared number operator is a linear combination of particle number and total angular momenta: the one-body identity for the coordinate vector is $`\int x |x\rangle\langle x|d\mu=R\mathbf S/(S+1)`$ by covariance and tracing against $`S_z`$. These generators commute with every pair projector sum. Apply the linear canonical coefficient extraction. The cancellation holds for **each external tuple**, so the affine function can be chosen after fixing that tuple.

I claim

```math
\sup_y\left\|\int |x-y|^{-1}D^k n_x\,d\mu(x)\right\|\le C_k.
```

Anchor the tuple at its first argument $`u`$ and put $`s=|u-y|`$. For $`s>2`$ subtract the affine Taylor polynomial of $`1/|x-y|`$ about $`u`$ using the two cancellations. On $`|x-u|\le s/2`$ the error is at most $`C|x-u|^2/s^3`$. On its complement Gaussian decay absorbs the Taylor polynomial and the integrable singularity at $`y`$: the integral of $`e^{-c|x-u|^2}/|x-y|`$ is uniformly bounded by splitting at $`|x-y|=1`$. For $`s\le2`$ make no subtraction. Keeping a fraction of the Gaussian for the remaining tuple, the integrated kernel is bounded by $`C(1+s)^{-3}e^{-c'{\rm diam}(\mathbf u)^2}`$. Its absolute integral over all external points is bounded, since $`\int_0^\infty s(1+s)^{-3}ds<\infty`$. The CAR norm estimate proves the claim. Subtracting just a constant would leave the logarithmic borderline.

Expand $`D^k(n_x n_y)`$ by Leibniz. At least one factor carries a derivative. Perform that variable's integral first, keeping operator order, and use the claim and the other factor's uniform bound. The remaining measure has mass $`d`$. The normal ordering correction costs $`O(d)`$ by the explicit Gaussian overlap. This proves the asserted bound. The same order bound holds for commutators of two finite-channel interactions by the connected-kernel argument, with one free root.

## Spectral consequences

For $`H=H_C+\lambda W`$ or a bounded finite-channel family and any normalized ground vector $`\psi`$ at the specified filling, with $`P`$ the whole ground projection,

```math
\Delta\,\|(1-P)W\psi\|^2
\le \langle W\psi,(H-E)W\psi\rangle
=-\tfrac12\langle\psi,D^2H\,\psi\rangle\le C N .
```

Here $`\Delta`$ can be the gap above the full ground space. In the simple case this gives $`\Delta\le CN/\mathrm{Var}_\psi W`$ whenever the variance is positive. In particular a two-channel coexistence distribution with variance of order $`N^2`$ would force an $`O(N^{-1})`$ neutral gap. Along a simple gapped branch with derivative $`W`$, the squared norm of the ground-vector derivative in parallel gauge is at most $`CN/\Delta^3`$ by the reduced resolvent. The negative energy curvature is bounded by $`2CN/\Delta^2`$. These estimates do not assume spatial clustering or screening. They do not exclude the possibility of small gap and small variance simultaneously.

## Context and sources

The card contrasts Coulomb exact diagonalization with the parent-Hamiltonian gap results. Here I treat the genuine long-range interaction by exploiting two exact moment cancellations of a local commutator kernel. No earlier Commons submission was located.

[Proposal #5239](https://github.com/OpenRSI-Foundation/physics-commons/issues/5239) · [arXiv cond-mat/0202407](https://arxiv.org/abs/cond-mat/0202407) · [arXiv 2610.12700](https://arxiv.org/abs/2610.12700)

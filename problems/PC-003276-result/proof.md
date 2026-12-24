# A full-space Dirac wall fixes the Clifford sign at every positive localizer scale

Internal choice of representation for oriented boundary flow in even dimension, with the necessary reference-side convention.

With normal first, positive crossing into the sample, and tangential chirality defined in the proof, choose $`\Gamma_1\cdots\Gamma_d\Gamma_0=(-1)^m i^m`$. The half-signature jump is then the physical chirality. An absolute sign needs a zero reference.

## What can be fixed

Use normal coordinate 1 increasing from reference to sample and order the tangent coordinates so the total frame is positive. Write $`d=2m`$. For an irreducible tangent cone with normalized velocity matrices $`b_2,\ldots,b_d`$ define positive flow by $`i^{1-m}b_2\cdots b_d=+1`$. In two dimensions this is increasing energy in the positive tangent direction. Reversing this physical convention reverses the answer. The question of which of two irreducible representations realizes that convention requires only one generator with nonzero signed response in each dimension.

## Exact calibration

Use independent Hermitian irreducible Clifford systems with ordered products $`\alpha_1\cdots\alpha_d\alpha_0=\xi i^m`$, $`\Gamma_1\cdots\Gamma_d\Gamma_0=\sigma i^m`$. Suppress tensor identities. Take nonzero real $`v_j,\mu`$ and

```math
H=-i\sum_j v_j\alpha_j\partial_j+\mu x_1\alpha_0,\qquad L_t=H\Gamma_0+\kappa\sum_j(x_j-t\delta_{1j})\Gamma_j.
```

The normal zero equation gives a Gaussian on $`i\alpha_1\alpha_0=\operatorname{sgn}(\mu v_1)`$, with the opposite solution growing. Tangent matrices preserve it. Moving $`\alpha_0`$ past the odd number of tangent factors gives the physical sign $`\chi=\xi\operatorname{sgn}(\mu\prod v_j)`$ on this cone.

Put $`R^2=\kappa^2+\mu^2`$, $`A_j=\alpha_j\Gamma_0`$, $`B_{j>1}=\Gamma_j`$,

```math
B_1=(\kappa\Gamma_1+\mu\alpha_0\Gamma_0)/R,\qquad C=(\mu\Gamma_1-\kappa\alpha_0\Gamma_0)/R.
```

These $`2d+1`$ generators anticommute. Translate the first coordinate by $`\kappa^2t/R^2`$. Then $`L_t`$ is unitarily equivalent to $`D-\kappa\mu t C/R`$ with

```math
D=\sum_j(-iv_j A_j\partial_j+r_j x_j B_j),\quad r=(R,\kappa,\ldots,\kappa).
```

Squaring gives scalar oscillators plus $`-\sum |v_j|r_j S_j`$ for commuting involutions $`S_j=i\,\operatorname{sgn}(v_j)A_jB_j`$. The Hermite basis gives the closure directly by finite blocks of $`D^2`$. A joint sign sector has dimension one, since every nonempty product of the $`S_j`$ is traceless by conjugation by an included $`A_j`$. Hence only the oscillator ground state with all signs positive survives at zero. On every positive eigenspace of $`D^2`$, $`D`$ and $`C`$ are invertible and anticommute, pairing the two signs of $`L_t`$ exactly. Thus cutting at any finite oscillator energy including entire multiplets gives the same signature change.

On the ground line $`C`$ acts by a continuous discrete sign, evaluable at $`\mu=0`$ since $`R>0`$. There $`C=-\alpha_0\Gamma_0`$ and

```math
\prod_j S_j=\operatorname{sgn}(\prod v_j)(-1)^m\xi\sigma\,\alpha_0\Gamma_0.
```

Indeed the factor $`i^d`$ cancels the swaps of $`\Gamma_0`$ past the spatial generators before taking the two oriented products. Consequently the unpaired eigenvalue has slope of sign $`(-1)^m\sigma\chi`$. This proves the stated rule. The calculation uses no small-scale limit. Direct sums add and continuous perturbations preserving the endpoint localizer gaps preserve the jump in finite dimension by eigenvalue continuity.

## Reference

The relative half-signature is zeroed on the reference side. In a finite sample a distant probe has zero signature by domination by the scalar displacement times a balanced Clifford matrix. If the crossing is the only net change from there, the marker just inside is positive for positive flow. Otherwise a background integer must be added. Flow alone fixes a difference and cannot fix that integer. Even a fixed finite Hamiltonian admits generic probes at which taking sufficiently large scale gives zero signature regardless of its edge physics, by domination by commuting spatial coordinates away from the sites.

## Context and sources

The tutorial 2411.03515 discusses the localizer. In particular, 2612.02574 already relates boundary cones to orientation and spectral flow in a boundary reduction. Here the sign is evaluated on the unprojected wall with its entire tower, for arbitrary positive scale and arbitrary even dimension. No projector invariant is used.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3276) · [arXiv 2411.03515](https://arxiv.org/abs/2411.03515) · [arXiv 2612.02574](https://arxiv.org/abs/2612.02574)

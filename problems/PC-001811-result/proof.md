# A single stabilizer phase switch must leave a perfectly readable conditional record

A sufficient symmetry postulate on arbitrary measurable ontic spaces. It concerns just one binary subgroup at one ray. No topology, invariant volume, measurable choice of null sets over the group or deterministic ontic dynamics is needed.

If the two settings of a phase switch fixing a ray have non-mutually-singular conditional laws almost everywhere for each preparation of that ray (implementations may depend on the preparation), pairwise epistemicity fails. The kernels may both move the input point. A quantitative version bounds preparation overlap by experimental errors.

## A binary stabilizer symmetry

Consider the reflection $`U=2|\psi\rangle\langle\psi|-I`$. Operationally the controls are leaving an unused orthogonal sector alone and applying a common phase $`\pi`$ to it. At **one** ray ask that for each preparation $`\mu`$ of that ray there exist implementations $`K_0,K_1`$ of $`I,U`$ such that outside a single $`\mu`$-null set,

```math
K_0(\lambda,\cdot)\ \text{and}\ K_1(\lambda,\cdot)
 \quad\text{are not mutually singular}.
```

Equivalently, even given the microscopic input, the output alone cannot encode the stabilizer setting with zero error in a single trial. This is a symmetry in the sense of some residual ambiguity under exchange of the two settings of this subgroup, a minimal stochastic version of insensitivity to the empty-arm control. The amount and location of common output mass may depend on the input without a uniform lower bound. On general measurable spaces take the displayed condition literally with a measurable exceptional null set.

The physical assumption is that a switch on an unoccupied sector need not write a perfectly reliable microscopic record into the carrier. The apparatus or an external controller is not part of the ontic space of the carrier. For example, a shared noise branch of any positive input-dependent probability suffices, even if it completely randomizes some hidden variables. Ensemble invariance alone compares averages and permits disjoint conditional outputs. Deterministic realizations with a literal identity as the first map would recover pointwise invariance for this one switch, whereas the stochastic assumption allows substantially more.

## The obstruction

For any unit $`\eta\perp\psi`$ let $`\phi=(\psi+\eta)/\sqrt2`$. The two settings send $`\phi`$ to orthogonal rays. Fix a basis containing both and use the response $`f\in[0,1]`$ of the $`\phi`$ outcome, the same after either operation. Write $`Kf`$ for conditional expectation. Every preparation $`\nu`$ for $`\phi`$ satisfies

```math
\int (1-K_0 f+K_1 f)\,d\nu=0.
```

The integrand $`g`$ is nonnegative. Where it vanishes the first kernel puts probability one on the measurable set $`\{f=1\}`$ and the second puts zero there. Thus $`\mu(g>0)=1`$ while $`\nu(g>0)=0`$.

This last observation by itself only excludes overlap with the selected preparation. Pairwise epistemicity in the question is existential in **both** preparations. This is why I impose the binary symmetry for **every preparation of the chosen ray**, allowing the implementations to depend on that preparation. Equivalently one may impose it on a preparation dominating all those of the ray if such a preparation is available. The proof just given now excludes every pair for $`\psi,\phi`$, although their squared overlap is one half. This quantifier is essential. No preparation noncontextuality assumption is used.

In fact one can fix any squared overlap $`0<r\le1/2`$ if the binary property is available for each reflection with a negative subspace orthogonal to $`\psi`$. In dimension at least three choose the negative direction so that a given $`\phi`$ with that overlap has exactly half its norm squared in it, by tilting inside $`\psi^\perp`$. The same two-outcome discrimination works.

## Strictness and robustness

Hardy's pointwise indifference for stabilizers on the preparations implies the every-preparation binary version by choosing implementations fixing the input almost surely. For a strict converse failure take rays times a fair bit, prepare the named ray times that bit, and use the ordinary ray response. Give the identity its literal action. Implement every nonidentity unitary by its ray action and a fresh independent fair bit. This reproduces even sequences of unitary statistics. The binary laws share at least half their mass at each input on the fixed ray, yet no allowed implementation of the nontrivial reflection preserves the full ontic point almost surely. The question allows sets of kernels reproducing the statistics, without imposing reversible microscopic group actions. If both settings refresh the bit, both can move the input. A continuous auxiliary label with independent uniform refresh on both settings even permits zero point-return probability.

With errors, let the probabilities of missing the designated outcome for setting zero and reporting it for setting one be at most $`\epsilon_0,\epsilon_1`$ on $`\nu`$. If the conditional common mass is at least $`c>0`$ off a measurable bad set of $`\mu`$-mass at most $`\delta`$, then $`g\ge c`$ there since the common submeasure integrates $`1-f+f`$. Integrate against the greatest common submeasure of $`\mu,\nu`$ (minimum of densities relative to their sum). Its mass is bounded by

```math
\delta+(\epsilon_0+\epsilon_1)/c .
```

No measurable selection of conditional common submeasures enters this proof.

## Context and sources

This answers the symmetry question in Leifer's review using the orthogonalization idea behind Hardy's theorem. ABCL and Allen provide context for symmetry and preparation dependence. The change is to compare two output laws conditional on the same microscopic input, without requiring either output to be that input. No preceding Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1811) · [arXiv 1409.1570](https://arxiv.org/abs/1409.1570) · [arXiv 1303.2834](https://arxiv.org/abs/1303.2834) · [arXiv 1501.05969](https://arxiv.org/abs/1501.05969) · [arXiv 1205.1439](https://arxiv.org/abs/1205.1439)

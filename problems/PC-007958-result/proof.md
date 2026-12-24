# Overlap versus containment of the feed-forward zone in Fewster-Verch networks

For the literal nonempty-overlap routing rule on the card, even the summed channel can fail FV realizability for every compact localization. I separate this from a stronger causal routing rule.

A binary local POVM followed by a selected displacement at a node straddling the future boundary leaves a nonzero commutator across a null strip. No compact enlargement removes the commutator.

## Geometry

Work in 3+1 Minkowski space with the vacuum free massless real scalar, which has the split and Reeh-Schlieder properties. Put $`u=x^1-t`$. Start with a small neighborhood A of the origin and a nonnegative nonzero smooth bump $`f`$ there, positive at the origin. Use the binary target effect

```math
E=\tfrac12(1+\operatorname{Re}W(f)).
```

Use the known FV realization of a local POVM by a scalar probe in a bounded laboratory (the Fewster local measurement result used in 2607.12976). Fix the interaction and processing regions of this first scheme before choosing the next distances. No special conditional state update will be needed.

Choose a later time $`s`$ so a little box C at $`(s,0,0,0)`$ is strictly in the total future of the first processing region. Put B at $`(s,L+s,0,0)`$ with $`L`$ much larger than the previous laboratory sizes and $`s`$. B is spacelike to that laboratory. The second node has the same assigned interaction zone $`B\cup C`$ for both choices. Take a fixed small field displacement in C and opposite field displacements in B depending on the binary result. They are FV source kicks, implementable by the sum of two classical test sources in the two boxes. Use a trivial final outcome and a processing zone in the future. These interaction zones are causally orderable. The second intersects the required total future at C. Its conditional part B is **outside** that future. This is precisely the difference between the two routing rules.

## Channel obstruction

Take a small output box centered at $`Y=(T,L+T,0,0)`$ for arbitrarily large $`T`$. It is spacelike to the first laboratory and C but null-related to B. Choose a Weyl observable $`W(y)`$ there. The two kicks multiply it by opposite phases $`e^{\pm i\theta}`$ with $`\sin\theta\ne0`$. One can use a fixed nonnegative bump at B and rescale the test at Y. The massless causal kernel in four spacetime dimensions is proportional to $`\operatorname{sgn}(t)\delta(t^2-|\mathbf x|^2)`$, so positive bumps about null-separated centers with time-ordered supports have nonzero pairing.

The first scattering fixes $`W(y)`$ since it is spacelike to its interaction. Multiplicativity, then slicing out the probe, gives the total dual output

```math
W(y)[e^{i\theta}E+e^{-i\theta}(1-E)].
```

Take an earlier box at $`X=(-T,-T,0,0)`$. It is spacelike to Y and null-related to A. A Weyl translation there shifts the phase of $`W(f)`$ by a freely scalable nonzero amount by the same kernel argument. It changes E, since a nontrivial regular Weyl operator with a conjugate field has full circle spectrum. Thus the summed output fails to commute with the early algebra.

Suppose there were a single FV realization in some compact K. Choose $`T`$ large so Y is later and X earlier than all K. Take an input region given by a thin time slab about $`-T`$ intersected with $`u>L/2`$. This is causally convex and globally hyperbolic, outside the causal future of K. Its development contains the closed Y box because $`u`$ is nondecreasing to the past. The entire slab intersection is spacelike to the X box for small enough widths. The FV scattering support property therefore puts the nonselective output in an algebra commuting with that box, a contradiction. This argument excludes even reassignment to a larger compact set.

## Scope of the obstruction

The classical switch is the only noncausal resource. Overlap alone gives it access to a distant part of its own node. Requiring availability throughout the controlled source support excludes exactly this step. The example therefore also explains why a theorem for future-contained causal composition cannot be applied to the literal overlap rule.

## Context and sources

Section V.3.1 of 2607.12976 motivates the overlap wording. Its earlier network definition in Section IV C uses containment and the later construction uses nodes in the total future. I use the local POVM realization and displacement results described around Eqs. (25) and following, and FV causality, not an arbitrary localized unitary ansatz.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7958) · [arXiv 2607.12976](https://arxiv.org/abs/2607.12976) · [arXiv 1810.06512](https://arxiv.org/abs/1810.06512) · [arXiv 2106.09027](https://arxiv.org/abs/2106.09027)

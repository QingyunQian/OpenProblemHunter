# A causal network theory attaining the NSI curve

## Result and scope

For each point on the curve there exists a causal operational probabilistic theory, a normalized state $`S`$ of two ports and a binary test $`M`$ on two ports realizing it. The three preparations are independent copies of $`S`$. Only the two incident ports enter each $`M`$. The construction uses the freedom to have joint degrees of freedom invisible to separate tests. It does not require local tomography or the no-restriction hypothesis. Neither is a condition in the question.

I give the operational rules also for experiments other than the triangle. In particular, extending a few marginal distributions to a finite list of inflations would not by itself establish this result.

## Target probabilities

First take $`m\ge 0`$. Write


```math
s=(1+m)/2,\qquad t=\sqrt{s},\qquad a=t^3,\qquad w=(s-a)/2.
```


As a reference calculation, give each source a fresh Bernoulli bit with parameter $`t`$, and let the test output $`+1`$ just when both incident bits are 1. On a triangle the probabilities of $`+++`$, of **each** string with two pluses, of each with one plus, and of $`---`$, in that order, are


```math
a,\quad 0,\quad s-a,\quad 1-3s+2a.
```


Add $`-wxyz`$ to the probability of each sign string $`(x,y,z)`$. This preserves every proper marginal and gives


```math
p=(3a-s)/2,\qquad w,\qquad w,\qquad q=1-(5s-3a)/2.
```


These are nonnegative. In particular $`3t\ge1`$ and $`5s-3s^{3/2}`$ increases to $`2`$ on $`[1/2,1]`$. Their sum with multiplicities is 1. A single plus has marginal probability $`s`$, a specified pair of pluses has probability $`a`$, and the six mixed outcomes cancel in the third moment. Hence


```math
E_3=p-q=2s-1=E_1,\qquad E_2=4a-4s+1,\qquad
(1+2m+E_2)^2=16s^3=2(1+m)^3.
```


Flip all three recorded signs to cover $`m<0`$. It remains to realize the parity correction with independent resources.

## Local circuit rules

Fix $`t`$. There is one elementary port type. Systems are finite lists of ports, with identity wires, permutations, parallel and sequential composition. The elementary nonclassical devices are a preparation of two ports, discard of one port, and a destructive two-port test. Allow arbitrary finite classical randomization, classical processing, coarse graining and feed-forward, including choosing the devices and routing based on earlier outcomes. Events can be conditioned on in the usual way when of positive probability. The generators and these operations specify the allowed devices.

Here is linear bookkeeping for **open** circuits. For a list of $`n`$ ports use the real vector space with basis the partial matchings of the list, each matched pair carrying a length in $`\{1,2,3\}`$ and each unmatched port a bit. The empty list has space $`\mathbb R`$. A pair will be called an arc. These basis coordinates are formal and can have signed coefficients. They are not physical alternatives to be sampled. The states and tests admitted physically are specified by the circuits.

* Parallel preparation uses disjoint union of basis patterns extended bilinearly. Permutations relabel ports. Starting with scalar 1, each copy of $`S`$ appends, by this product, the same vector

```math
(1-t)[0,0]+t[1,1]+[\text{arc of length }1].
```

  The brackets with two bits denote two unmatched ports.
* Discard deletes an unmatched port with factor 1. On a matched port it sends the term to zero.
* For outcome $`x=\pm1`$, apply $`M_x`$ to the specified two ports and remove them. On two bits $`i,j`$ the factor is $`\mathbf 1\{x=2ij-1\}`$. On one bit and one arc end it is zero.
* On ends of **distinct** arcs of lengths $`h,k`$, join their other ends into an arc of length $`h+k`$ with coefficient multiplied by $`x`$. If $`h+k>3`$, the term vanishes.
* On the two ends of **one** arc of length $`h`$, erase it and multiply the coefficient by $`-wx\mathbf 1\{h=3\}`$.

Untouched coordinates are carried through. The same rules apply in the presence of any number of spectator ports, including when a measured end has its partner among the spectators. In particular the gate has no input telling it which network it is in.

To verify the interchange law, consider a fixed basis term and a collection of disjoint contractions. The ordinary bit factors commute. In the arc part the initial arcs and the prescribed joins form paths and cycles. Each surviving path has the sum of the original lengths and the product of the test signs. Each cycle gets that sign product times $`-w`$ for total length 3 and zero otherwise. A cut by discard, or a mixed bit and arc test, kills the term. All lengths are positive, so early removal of an overlong path gives the same zero in every order. Thus even on linked inputs the disjoint operations commute. Appending fresh states commutes with operations disjoint from them. This proves order independence for arbitrary fixed branches and consistency under grouping devices into circuits.

## Positivity in every context

Resolve all classical outcomes and choices in a closed experiment, so that the wiring is fixed. Apart from nonnegative classical factors, once identity wires and permutations are traced through, its connected components alternate sources with tests. Sources have two ends and tests consume two ends. Components are paths ending at discards or cycles, including a test fed twice by one source and the two-source cycle.

On expanding the preparation formula, every surviving component is entirely in bits or entirely in arcs. The sum of its bit contributions is precisely the probability from independent Bernoulli bits with the reference AND rule. Arcs give zero on paths. On a cycle of $`k`$ preparations the only arc contribution is


```math
-w\mathbf 1\{k=3\}\prod_{i=1}^k x_i.
```


Consequently each component has a nonnegative weight, by the target-probability calculation for $`k=3`$ and by the reference model otherwise. Disconnected components multiply, also when there are several corrected triangles. This proves positivity for every branch, regardless of the size of the rest of the experiment. This argument concerns the whole expansion, since positivity of the individual formal coordinates would be false.

## Causality, operational states and independence

Let $`u`$ be discard. As maps with arbitrary additional ports the rules give


```math
u^{\otimes 2}S=1,\qquad M_++M_-=u^{\otimes 2}.
```


The test identity holds on bits by exhaustiveness and on arc terms by sign cancellation or vanishing. Summing a final test therefore cuts its two inputs. Working backwards, the effect of a complete future experiment is discard on all its inputs. This also works for adaptive circuits by first applying the argument separately to each possible continuation of a classical outcome. Random choices sum to 1. All complete experiments are normalized, so each branch weight is in $`[0,1]`$. Ignoring any laboratory's test and its outputs replaces it by the same discard independently of its choice. This proves no-signalling between laboratories without a communication channel.

More explicitly, take as subnormalized preparations those generated by circuit events, with normalization given by discarding their output ports. A branch of zero weight has zero probability in every continuation by nonnegativity and the discard identities. Positive-weight branches divided by their weights define conditional states. Independent conditioning uses the product of the normalizations. Every generated transformation has nonnegative probabilities in arbitrary extensions by the closed-circuit argument. If operational separation is desired, identify devices equal in **all** circuit contexts, including ancillas. Substitution into a larger context preserves this equivalence by composition. There is a unique deterministic effect after this identification. Convex mixtures are implemented classically. For fixed port count the pattern space is finite dimensional. The normalized states can also be closed in operational coordinates since all probabilities are bounded and the linear identities and inequalities persist under limits.

In particular the state used by the three sources is exactly the disjoint product $`S\otimes S\otimes S`$. There is no shared choice of a source label or a joint preparation across the three edges. An arc initially connects only the two outputs of its own source. Any subsequent join occurs at a test. Factorization for disjoint experiments follows directly from the product rule. Joint coordinates on linked systems are essential here, just as an operation on one part of a nonlocally tomographic composite must be specified also on its extensions.

The parameter $`t`$ can simply be fixed when specifying the theory, which suffices for pointwise attainment with finite-dimensional systems. Alternatively, a single collection of devices for the entire curve is possible. Give arcs a type $`t`$, let $`S_t`$ create that type and its own bit weights, kill joins of unlike types, and use $`w(t)`$ on closure. In a connected component with unequal source types only the independent bit part survives. The same proofs apply. This last version can use arbitrarily many types and is unnecessary for the finite-dimensional assertion.

## Check against stronger assumptions

At $`t=99/100`$ one has $`q^2>(1-s)^3`$ by direct substitution. This violates the Finner bound on $`---`$ for the classes in which that bound is known. The construction makes no claim of realization in quantum theory or by wirings of ordinary non-signalling boxes. It answers the unrestricted NSI question by an explicit causal theory with restricted tests and joint system coordinates.

The accompanying `check.py` implements both the open-port operations and the component formula with exact fractions. It checks all outcomes and cuts for cycles of lengths 1 through 5 at four parameters, different orders of contraction, adaptive rewiring, and independent copies. The argument for arbitrary sizes and parameters is above.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

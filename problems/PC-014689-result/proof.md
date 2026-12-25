# Variable-number bosonic flash dynamics on timelike modes with a uniform binding gap

A construction for (a)–(d) in a regularized relativistic quantum theory with material mode geometry among its initial data.

Cubic conversion changes particle number while preserving a positive additive charge. A square-root charge jump instrument has an exact vacuum, finite rates and proper localization time $`1/(\lambda w)`$ for a cluster of charge $`w`$. The cluster has a uniform energetic gap against fission. Local elastic scattering can change spatial occupations.

## Material geometry and local quantum systems

Work in natural units. Take finitely many inertial future timelike tracks in Minkowski space. Each is specified by a crossing and unit tangent on the input cut. The geometry is part of the material data and can be specified on any Cauchy surface. Allow arbitrary configurations and boosts of these data. Use distinct lines, with finitely many designated encounter events where several pass through the same spacetime point. Empty tracks are available modes. Parallel tracks can resolve a spatial wave packet or alternative positions of a body. One can take classical mixtures of geometries by transporting their probability measure. No averaging over a purported normalized invariant distribution of boosts is involved.

Each track carries the bosonic Fock space of two species with annihilators $`a,h`$. The tensor product is the Fock space on the direct sum, so particles of like species are identical. The physical number observable and a conserved constituent charge on that track are

```math
N=a^\dagger a+h^\dagger h,\qquad W=a^\dagger a+2h^\dagger h.
```

Use arbitrary normal states with total charge bounded by any finite $`K`$, including spatially coherent few-particle packets and multiple large aggregates. This class is invariant. The formulas are consistent as $`K`$ increases.

## Particle production and binding

On the finite charge-$`w`$ block put

```math
B=(a^\dagger)^2 h+h^\dagger a^2,\quad
H_w=[Mw-\delta(w-1)_+]I+\epsilon B_w/s_w,
```

where $`B_w`$ is the restriction, $`s_w`$ the larger of one and its maximum absolute row sum in the occupation basis, $`M>\delta>0`$ and $`0<\epsilon<\delta/3`$. The vacuum block vanishes. These direct sums generate proper-time evolution. The interaction is local and bounded in each mode, with norm at most $`\epsilon`$ even without cutoff. In the charge-two sector a single heavy boson turns into two light bosons with probability $`\sin^2(\epsilon \tau)`$ and the reverse process also occurs. Species counters distinguish the outputs. The charge cannot be substituted for actual particle count since the two observables have different spectra even in a fixed charge sector.

For $`w=r+s`$ with both parts positive, the lowest rest energy of two separated clusters exceeds the highest rest energy of the single cluster by at least $`\delta-3\epsilon`$. This follows by subtracting the scalar parts and budgeting one perturbation for each cluster. Iteration covers arbitrary fission. Kinetic energy of relative motion can only raise the threshold in the center-of-momentum frame. Thus the same modes support energetically bound composite bodies with $`w/2\le N\le w`$. These are unresolved bound objects at the regulator scale.

To allow spatial scattering, at a four-track encounter take any unitary rotation between the configurations with two separate unit charges on tracks 1,2 or on 3,4 and the other two empty. Extend by identity on the complement. Require $`u_1+u_2=u_3+u_4`$ for the four-velocities. Opposite incoming velocities and a rotated opposite pair at the same speed suffice. The gate conserves number, total charge and the four-momentum $`\sum_j u_j^\mu H_j`$ because each occupied mode in the rotating space has exactly energy $`M`$. This is an optional point scattering of the guided theory. Number change itself occurs continuously away from vertices.

## Local instrument and global history measure

On a track segment of proper length $`t`$ use no-event evolution $`V(t)=\exp[-iHt-\lambda Wt/2]`$ and jump $`J=\sqrt{\lambda W}`$ at the spacetime point on the track. For $`k`$ ordered times insert $`J`$ between successive $`V`$ factors including both end intervals. Square by the Born rule against ordered Lebesgue measure. On charge $`w`$ the integrated effect for $`k`$ is exactly

```math
e^{-\lambda wt}(\lambda wt)^k/k!
```

times identity, including the no-event term. Thus the effects sum to identity on the full space. Use tensor identities elsewhere. At encounters apply the unitary. Flash times exactly at vertices have zero probability.

This constructs the joint law by composing instruments in causal order. Operations at incomparable events act on disjoint track factors and commute, including their adjoints. Refining a segment has no effect on the law after integrating unobserved records by the semigroup and ordered-time partition. Any two linear extensions of a finite encounter order are connected by adjacent incomparable swaps. The same applies with flashes inserted. Hence all slicings agree. Nonnegative instrument weights and their normalization give consistent probability laws on bounded slabs. Finite proper lengths, finitely many tracks and hazard at most $`\lambda K`$ per track exclude explosion. Exhaustion gives the full process. Coincident spatial crossings have zero flash probability so even the track index can be recovered almost surely from the geometry and flash points.

Lorentz transformations and translations move the input cut, tracks, encounters and flashes together. Proper lengths, local matrices in the scalar species basis and the encounter condition are invariant. No simultaneity convention enters the law. To test signalling, propagate an effect for a collection of bins backwards. Summing ignored outcomes acts by unital dual maps. They preserve identity outside the incoming causal links of those bins. Encounter gates only enlarge support to incoming tracks at the same point. A trace-preserving intervention outside the causal past therefore cannot change the marginal. This holds for entangled inputs, without requiring independence of conditioned distant outcomes.

## Stability, rates and amplification

All flash operators annihilate the vacuum, which all deterministic operations preserve. The ignored-outcome generator on a segment has dissipator $`J\rho J-\{J^2,\rho\}/2`$. Its dual kills $`N`$ and $`H`$ since both commute with $`W`$. Mean four-momentum is conserved even at the encounters. The continuous number drift per unit proper time has magnitude at most $`2\epsilon K`$ per track from the commutator. Individual conditional changes are bounded on the cutoff and occur with bounded intensity. In each fixed frame energies are bounded by a finite sum of boosted block norms. The laboratory rate follows by proper-time dilation. In particular there is no singular creation or heating pulse at an encounter.

For a bound body in a superposition of two disjoint comoving tracks, each alternative carrying charge $`w`$ and the other track empty, the no-flash survival probability to time $`t`$ is $`e^{-\lambda wt}`$. The first flash annihilates the opposite alternative and the integrated selection probabilities are exactly the Born weights. This persists through the internal conversion because it commutes with $`W`$. On an isolated charge-one superposition the chance of any disturbance by time $`t`$ is at most $`\lambda t`$, and conditioned on silence the normalized motion is unchanged. A microscopic rate can therefore coexist with arbitrarily fast macroscopic localization. Amplification is a statement about resolved positions within the same geometry, not averaging over distinct classical geometries.

## Context and sources

Tumulka identifies changing particle number as an extension of interacting rGRWf. Dowker and Henson study lattice collapse. I use a different regulator with transforming timelike modes and an explicit interaction, binding and scattering model. It requires no vacuum subtraction of the kind discussed by Piccione.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14689) · [arXiv 2002.00482](https://arxiv.org/abs/2002.00482) · [arXiv quant-ph/0209051](https://arxiv.org/abs/quant-ph/0209051) · [arXiv 2610.10980](https://arxiv.org/abs/2610.10980)

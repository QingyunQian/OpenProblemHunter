# Charge-blindness and a number-sensitive flash instrument on prescribed timelike tracks

**Partial result**. The construction is conditional on prescribed timelike modes and encounter events. This extra geometry fixes the possible flash locations. The law has covariant transformation properties for the state and geometry together. It does not supply a state-only solution of condition (b).

The original charge instrument is blind to particle conversion. Replacing the jump by $`\sqrt{\lambda N}`$ makes conversion observable. Starting from a heavy particle the no-flash probability differs from the zero-conversion law at order $`-\lambda\epsilon^2 t^3/3`$. On the prescribed geometry the modified instrument has normalized probabilities, bounded energy drift, vacuum stability and a localization scale between $`1/(\lambda w)`$ and $`2/(\lambda w)`$ for charge $`w`$.

## Material geometry and local quantum systems

Work in natural units. Take finitely many inertial future timelike tracks in Minkowski space. Each is specified by a crossing and unit tangent on the input cut. The tracks and designated encounters are prescribed extra classical data, independent of the occupation state. They must be supplied even for initially empty modes. Allow arbitrary configurations and boosts of these data. Use distinct lines, with finitely many designated encounter events where several pass through the same spacetime point. Empty tracks are available modes. Parallel tracks can resolve a spatial wave packet or alternative positions of a body. One can take classical mixtures of geometries by transporting their probability measure. No averaging over a purported normalized invariant distribution of boosts is involved.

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

## Reference instrument and global history measure

On a track segment of proper length $`t`$ use no-event evolution $`V(t)=\exp[-iHt-\lambda Wt/2]`$ and jump $`J=\sqrt{\lambda W}`$ at the spacetime point on the track. For $`k`$ ordered times insert $`J`$ between successive $`V`$ factors including both end intervals. Square by the Born rule against ordered Lebesgue measure. On charge $`w`$ the integrated effect for $`k`$ is exactly

```math
e^{-\lambda wt}(\lambda wt)^k/k!
```

times identity, including the no-event term. Thus the effects sum to identity on the full space. Use tensor identities elsewhere. At encounters apply the unitary. Flash times exactly at vertices have zero probability.

This constructs the joint law by composing instruments in causal order. Operations at incomparable events act on disjoint track factors and commute, including their adjoints. Refining a segment has no effect on the law after integrating unobserved records by the semigroup and ordered-time partition. Any two linear extensions of a finite encounter order are connected by adjacent incomparable swaps. The same applies with flashes inserted. Hence all slicings agree. Nonnegative instrument weights and their normalization give consistent probability laws on bounded slabs. Finite proper lengths, finitely many tracks and hazard at most $`\lambda K`$ per track exclude explosion. Exhaustion gives the full process. Coincident spatial crossings have zero flash probability so even the track index can be recovered almost surely from the geometry and flash points.

For condition (b) this establishes **conditional covariance** only. Lorentz transformations and translations move the input cut, tracks, encounters and flashes together. Proper lengths, local matrices in the scalar species basis and the encounter condition are invariant. No simultaneity convention enters the law. To test signalling, propagate an effect for a collection of bins backwards. Summing ignored outcomes acts by unital dual maps. They preserve identity outside the incoming causal links of those bins. Encounter gates only enlarge support to incoming tracks at the same point. A trace-preserving intervention outside the causal past therefore cannot change the marginal. This holds for entangled inputs, without requiring independence of conditioned distant outcomes.

## Reference instrument. Stability, rates and amplification

All flash operators annihilate the vacuum, which all deterministic operations preserve. The ignored-outcome generator on a segment has dissipator $`J\rho J-\{J^2,\rho\}/2`$. Its dual kills $`N`$ and $`H`$ since both commute with $`W`$. Mean four-momentum is conserved even at the encounters. The continuous number drift per unit proper time has magnitude at most $`2\epsilon K`$ per track from the commutator. Individual conditional changes are bounded on the cutoff and occur with bounded intensity. In each fixed frame energies are bounded by a finite sum of boosted block norms. The laboratory rate follows by proper-time dilation. In particular there is no singular creation or heating pulse at an encounter.

For a bound body in a superposition of two disjoint comoving tracks, each alternative carrying charge $`w`$ and the other track empty, the no-flash survival probability to time $`t`$ is $`e^{-\lambda wt}`$. The first flash annihilates the opposite alternative and the integrated selection probabilities are exactly the Born weights. This persists through the internal conversion because it commutes with $`W`$. On an isolated charge-one superposition the chance of any disturbance by time $`t`$ is at most $`\lambda t`$, and conditioned on silence the normalized motion is unchanged. A microscopic rate can therefore coexist with arbitrarily fast macroscopic localization. Amplification is a statement about resolved positions within the same geometry, not averaging over distinct classical geometries.

## Why the original flash statistics miss the conversion

Write $`C=B_w/s_w`$ blockwise, zero on charges zero and one. On every track $`C`$ commutes with every charge and hence with all the original flash operators and their no-event damping factors. It also commutes with the encounter unitaries. On the local subspace rotated by an encounter the conversion vanishes, and its orthogonal complement is invariant by self-adjointness. The scalar energies are functions of charge. For each complete history the conversion unitaries can therefore be moved to the final cut. They disappear from its effect $`K^\dagger K`$. The entire original joint law is independent of $`\epsilon`$, including at zero, even for entangled inputs. This argument is for the prescribed dynamics, without extra interventions that probe species.

## Number-sensitive variant on the same prescribed geometry

Replace the reference jump and propagator on each track by
```math
 J_N=\sqrt{\lambda N},\qquad V_N(t)=\exp[(-iH-\lambda N/2)t].
```
The exponential is a single matrix exponential. The old charge Poisson formula generally fails for this instrument.

**Visibility of conversion.** On an isolated charge-two track start with one heavy quantum. Strip the common scalar phase, write the no-event amplitudes as $`h(t),b(t)`$ for one heavy and two light quanta, and put $`S=|h|^2+|b|^2`$. The charge-two conversion matrix has unit off-diagonal entries after normalization. Thus
```math
 h'=-\lambda h/2-i\epsilon b,\quad b'=-\lambda b-i\epsilon h,\quad
 S'=-\lambda S-\lambda |b|^2 .
```
As $`b(t)=-i\epsilon t+O(t^2)`$,
```math
 S(t)=e^{-\lambda t}\left(1-\lambda\int_0^t e^{\lambda s}|b(s)|^2 ds\right)
 = e^{-\lambda t}-\lambda\epsilon^2t^3/3+O(t^4).
```
A no-flash event already distinguishes a nonzero conversion amplitude from zero.

**(a) Probability law.** On each charge cutoff, differentiation gives $`-d(V_N^\dagger V_N)/dt=V_N^\dagger J_N^2 V_N`$. Integrating partitions probability into silence and the first event. Iterate with the normalized post-event state, or equivalently use products of unnormalized Kraus operators for ordered times. For a slab of proper duration $`t`$ on one track, the probability of at least $`r`$ events is at most $`(\lambda Kt)^r/r!`$ by contraction and the simplex volume. This tends to zero. The finite track set and finite encounters give a normalized nonexplosive joint law, compatible with refinement. Every operation preserves the total charge cutoff, which may be taken arbitrarily large.

**(b) Conditional spacetime properties.** For geometry $`G`$, histories in a measurable set $`D`$ and a Poincaré transformation $`g`$, the law satisfies $`P_{gG,g\rho}(gD)=P_{G,\rho}(D)`$ with the initial cut transformed too. This follows from proper-time lengths and relabelling the scalar track spaces. The disjoint-factor commutations and backward support argument above apply unchanged to the number jump. The new operators need not commute on one track because that order is timelike. Thus the law on the given network is foliation independent and respects microscopic parameter independence for local interventions with geometry fixed. The state alone does not select the network. For example translating a single occupied track while keeping its abstract internal density matrix fixed translates the entire support of the point process.

**(c) Vacuum and rates.** The vacuum is dark and invariant. The ignored-outcome dissipator on observables is $`-\lambda[\sqrt N,[\sqrt N,O]]/2`$. It kills $`N`$, so the number drift bound from the Hamiltonian survives. It need not kill $`H`$. In a fixed charge block the only affected entries are the conversion links between $`n`$ and $`n+1`$. Each acquires the factor $`-\lambda(\sqrt{n+1}-\sqrt n)^2/2`$ in the dissipator. For $`w\ge2`$, $`n\ge w/2`$ and the squared difference is at most $`1/(2w)`$. The absolute row-sum normalization gives
```math
 \|\mathcal D^*(H_w)\|\le\lambda\epsilon/(4w).
```
It vanishes in the two lower sectors. Summing over finitely many tracks gives finite ensemble energy drift, including in a fixed boosted frame. Encounters conserve four-momentum. Unlike the reference instrument, this variant is not claimed to conserve mean energy between encounters.

**(d) Localization.** For a charge-$`w`$ body on either of two resolved comoving tracks before any encounter, $`w/2\le N\le w`$. The differential survival identity implies
```math
e^{-\lambda wt}\le S_w(t)\le e^{-\lambda wt/2}.
```
The first flash eliminates the alternative with vacuum on its track. Integrating the first-event law to infinity gives the initial branch weights since each occupied branch has vanishing survival. The mean time lies in the claimed interval. The Hamiltonian binding gap is unchanged. On one unit of charge the rate is exactly $`\lambda`$ and no-event motion after normalization is unchanged. More generally on an isolated few-particle sector of charge at most $`k`$, the probability of a flash by time $`t`$ is at most $`\lambda kt`$ and Duhamel gives $`\|V_N(t)-e^{-iHt}\|\le\lambda kt/2`$. Thus the modification retains amplification on this geometry.

## Context and sources

Tumulka identifies changing particle number as an extension of interacting rGRWf. Dowker and Henson study lattice collapse. I use a different regulator with transforming timelike modes and an explicit interaction, binding and scattering model. It requires no vacuum subtraction of the kind discussed by Piccione.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14689) · [arXiv 2002.00482](https://arxiv.org/abs/2002.00482) · [arXiv quant-ph/0209051](https://arxiv.org/abs/quant-ph/0209051) · [arXiv 2610.10980](https://arxiv.org/abs/2610.10980)

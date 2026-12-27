# Small oscillation on the full bounded-orbit set

**Theorem.** Let $`f`$ be a complex Hénon map as in PC-1586, of dynamical degree $`d`$. On its compact bounded-orbit set $`K`$, every real Hölder potential $`\phi`$ with

```math
\sup_K\phi-\inf_K\phi<\log d
```

has exactly one equilibrium probability. In fact at most one ergodic equilibrium probability can have positive entropy, without the oscillation condition.

The proof uses all-dimensional smooth symbolic coding. The localization to $`K`$ is part of the argument. In particular we will take no pressure on the ambient compact extension. Reference keys are expanded at the end.

## 1. Reduction to positive entropy

Take a bounded open neighborhood $`U`$ of $`K`$ with compact closure in $`\mathbb C^2`$. There is a smooth diffeomorphism $`F`$ of the four-sphere agreeing with $`f`$ on $`\overline U`$. Indeed use a smooth isotopy of the real ambient space from the identity to $`f`$. One can use a translation, a path of positive-determinant linear maps and the dilation isotopy $`t^{-1}(f(tx)-f(0))`$, which extends at zero with value $`Df(0)x`$. Smoothly reparametrize at the joins. Cut off the time-dependent velocity field outside a large ball while keeping it unchanged on a neighborhood of the compact track of $`\overline U`$. Its time-one map is the identity near infinity. Importantly,

```math
\bigcap_{j\in\mathbb Z}F^j U=K.
 \tag{1}
```

A full orbit in $`U`$ is a bounded two-sided $`f`$ orbit, and conversely every orbit in $`K`$ stays there.

By Newhouse's entropy upper semicontinuity for smooth diffeomorphisms of closed manifolds, restricted to the compact space of invariant probabilities on $`K`$, the variational maximum is attained. The Bedford–Lyubich–Smillie maximal entropy measure on $`K`$ has entropy $`\log d`$. Comparison with this measure gives

```math
h_\nu(f)\ge \log d-\operatorname{osc}_K\phi
```

for every equilibrium probability $`\nu`$. Entropy is affine under ergodic decomposition and almost every ergodic component of a maximizer is a maximizer. Thus it suffices to rule out two distinct positive-entropy ergodic maximizers on $`K`$.

Suppose that $`\mu_1,\mu_2`$ are such measures. On $`K`$ the derivative is complex linear in complex dimension two. Ruelle's inequality applied in both time directions forces one positive and one negative complex Lyapunov exponent, each repeated twice over the reals. Choose $`\chi>0`$ strictly smaller than the moduli of all four complex exponents of these two measures.

## 2. A countable graph over the isolating neighborhood

Use [BCS2, Theorem 10.5] with $`X=M=S^4`$, for $`F`$ and this $`\chi`$. We specify the inputs because the graph provided in this step need not be irreducible. We use items 1–6 and 8, which require no strong positive recurrence. We obtain a locally compact two-sided countable Markov shift $`\Sigma`$, a Hölder intertwining map $`\pi`$, and the following properties.

1. Every ergodic $`\chi`$-hyperbolic probability lifts ergodically. Projection preserves entropy of ergodic shift probabilities. On the regular part (some symbol recurring infinitely often in positive time and some symbol recurring infinitely often in negative time) the map is finite-to-one.
2. The stable and unstable spaces over the coding vary continuously in the sequence and have contraction in the indicated time directions. They agree almost everywhere with the respective Lyapunov spaces of the hyperbolic measures here. Indeed the contraction bounds imply inclusions, and the dimensions must sum to the ambient dimension. This applies also at periodic sequences.
3. On the inverse image of a fixed $`(\chi,\varepsilon)`$ Pesin block, finitely many cylinders suffice up to a null set for any invariant shift probability, for the $`\varepsilon`$ in [BCS2, Definition 8.5(a)]. In particular this applies to a compact uniformly hyperbolic set of rates strictly stronger than $`\chi`$.
4. There is a locally finite Bowen relation on symbols. Two regular sequences coding the same point have related symbols at each time, with only finitely many options for the second symbol given the first.

Pass to a centered higher-block presentation so long that every block cylinder meeting $`\pi^{-1}(K)`$ projects into $`U`$. This is possible by Hölder continuity and the positive distance to the complement. Delete every symbol whose cylinder misses $`\pi^{-1}(K)`$ and take the induced graph. Its shift $`\Sigma_K`$ is exactly $`\pi^{-1}(K)`$ by (1), as all translates of every retained sequence project into $`U`$. It retains the needed properties. In particular for regular higher-block sequences the original sequences are regular and coordinatewise affiliation of finite blocks is locally finite. All lifts of measures on $`K`$ give this closed invariant subshift full measure.

## 3. One irreducible component for the periodic data

Consider **all** periodic orbits in $`K`$ having a negative and a positive complex exponent of moduli strictly larger than $`\chi`$. These are countable, since each is isolated for its period. Any two such saddle orbits have transverse heteroclinic intersections in both directions for the polynomial diffeomorphism [BLS, Theorem 9.6, also recalled in DL]. The full connecting orbits are in $`K`$, since both tails converge to the respective periodic orbits. The transverse connections thus also exist for $`F`$ with the same local derivatives.

Every finite list of these orbits is contained in a compact transitive hyperbolic set $`B\subset K`$ with uniform rates strictly stronger than $`\chi`$ and with an ergodic measure of full support. Here are details of localization in the standard construction [BCS1, Lemma 3.11]. Use a slightly larger exponent still below the rates of the finite list. Take the finite orbits and one transverse connecting orbit for each ordered pair. Their union is compact hyperbolic with a margin in the rates. Along a connecting orbit the stable space comes from the target and the unstable one from the source. Transversality and inclination give convergence to the end splittings on the tails. Estimates follow there by taking fixed long blocks at the end cycles, absorbing finitely many intermediate iterates in a constant. The hyperbolic estimates with a smaller margin persist on the maximal invariant set of a small neighborhood, chosen inside $`U`$, by invariant cones.

Shadow a strongly connected finite graph of pseudo-orbits consisting of the cycles and long finite pieces of the connections, with the endpoint jumps to and from the appropriate cycle phases as small as necessary. The shadow lies inside this neighborhood at all times and is unique there at the chosen shadowing scale by expansivity. Thus the shadowing map is continuous, carries the periodic paths of the original cycles to those cycles and gives the desired compact transitive image $`B`$ by (1). A fully supported irreducible finite-state Markov probability projects to an ergodic full-support probability on $`B`$.

Lift this probability using Section 2. The lift has compact support. Indeed property 3 puts it on finitely many symbols almost surely (a finite collection of cylinders, and invariance to shift any specified coordinate to zero). Invariance at all times then gives finite alphabet support. Its support is transitive by ergodicity, maps onto $`B`$ by compactness, and lies in one irreducible component of $`\Sigma_K`$. To see the last point, any two symbols on the support have positive-measure cylinders, so paths exist in both directions. Every sequence on this finite alphabet is regular, and the fibers over each of the selected periodic orbits there are finite. Hence each selected orbit has a periodic lift in that component.

For a countable list apply the preceding result to successive initial segments. There are only finitely many periodic lifts over the first orbit, so one irreducible component $`\Sigma_*`$ works along an unbounded subsequence and therefore for every orbit on the list. If the list is finite the finite argument suffices. Its nonemptiness also follows from the periodic approximations below, which use only Section 2.

## 4. Transferring the two measures into that component

Fix either $`\mu_i`$ and an ergodic lift $`\widehat\mu`$ on $`\Sigma_K`$. Take a typical two-sided recurrent sequence and close its words from time zero to just before return times to growing centered cylinders about the same sequence, taking the return times much larger than the cylinder lengths. The resulting periodic probabilities $`\eta_j`$ converge weakly to $`\widehat\mu`$. Indeed frequencies of every fixed finite cylinder converge by genericity and the vanishing boundary proportion. Tightness follows from convergence of the one-symbol distributions to a probability on a countable alphabet, stationarity and allocation of summably small errors to the coordinates in $`\mathbb Z`$.

For large $`j`$ the periodic projections belong to the list of Section 3. To check this step use on each coded plane $`E=E^s,E^u`$ the observable

```math
A_E(v)=\tfrac12\log \left|\det_{\mathbb R}
 \left(DF_{\pi v}: E(v)\longrightarrow E(\sigma v)\right)\right|
```

using metric volumes. The resulting periodic sequences based at time zero converge to the chosen typical sequence, since the returns match growing centered blocks. The two ranks at that sequence are two by hyperbolicity and complex multiplicity. Hence for large indices they are two along the entire periodic code by continuity at time zero and invariance along each orbit. The observables are bounded and continuous there, or on all of $`\Sigma_K`$ using the respective volume in each locally constant rank. Their integrals at the original lift and at the periodic lifts are the respective complex exponents by multiplicity two. Thus both rates stay strictly beyond $`\chi`$ for all large $`j`$.

Now take periodic lifts in $`\Sigma_*`$ of those same projected orbits with uniform probabilities $`\eta'_j`$. Align their phases with the earlier periodic lifts. For each finite set of symbols $`A`$ its finite Bowen neighborhood $`A'`$ satisfies

```math
\eta'_j\{v_0\in A'\}\ \ge\ \eta_j\{v_0\in A\}.
```

Indeed compare coordinatewise over a common multiple of the two periods using property 4. Tightness of the zero-coordinate distributions transfers to the new lifts and, as above, implies tightness on the shift. Take a weak limit along a subsequence. It lives on $`\Sigma_*`$, since membership in the component requires every symbol to belong to a fixed subset of a discrete alphabet, a closed condition. By continuity and equivariance it is invariant and projects to $`\mu_i`$. Almost every ergodic component also projects to $`\mu_i`$ by extremality. This gives an ergodic lift in $`\Sigma_*`$ for each of the two measures. The argument is a measure-level version of the component selection in [BCS1, Lemmas 3.12–3.13], performed after imposing (1).

## 5. Uniqueness on the common component

Every invariant probability on $`\Sigma_*`$ projects into $`K`$ with the same entropy, by Section 2 and ergodic decomposition. Hence for the bounded Hölder potential $`\phi\circ\pi`$ its variational pressure there is finite, bounded by the pressure on $`K`$. Both lifts attain the latter pressure, so both are equilibrium probabilities on this same irreducible shift.

The Buzzi–Sarig uniqueness theorem [BS] applies. For clarity, the two-sided Hölder case reduces to the one-sided summable-variation case. For $`\psi=\phi\circ\pi`$ choose a fixed admissible past for each initial symbol and let $`v^+`$ denote the resulting sequence with the future of $`v`$. The bounded transfer

```math
b(v)=\sum_{j\ge0}\left[\psi(\sigma^j v)-\psi(\sigma^j v^+)\right]
```

converges uniformly by exponential variation. Splitting the sum at half the common block length shows exponential variation for $`b`$ as well. The function $`\psi-b+b\circ\sigma`$ depends only on the future by cancellation for pairs with the same future. It has summable one-sided variations by using the same chosen past. Invariant probabilities on the one-sided shift have unique stationary natural extensions with the same entropy. The countable Markov shift variational principle identifies the finite pressure here with Gurevich pressure. Thus there is at most one such lift. This contradicts distinct projections and proves the theorem.

## Sources

* [BLS] E. Bedford, M. Lyubich and J. Smillie, [Polynomial diffeomorphisms of the complex plane in dimension two, IV](https://arxiv.org/abs/math/9205210), maximal entropy measure and Theorem 9.6.
* [DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms](https://arxiv.org/abs/1305.2898), the classical transverse connection fact recalled in the proof of Theorem A′, around p. 49. Only the general saddle connection fact is used, with no dissipation restriction.
* [BCS1] J. Buzzi, S. Crovisier and O. Sarig, [Measures of maximal entropy for surface diffeomorphisms](https://arxiv.org/abs/1811.02240), Section 1.6, Section 3.4 and the discussion of Newhouse's entropy theorem. The surface-specific conclusions are not needed.
* [BCS2] The same authors, [Strong positive recurrence and exponential mixing for diffeomorphisms](https://arxiv.org/abs/2501.07455), Definition 8.5 and Theorem 10.5, all-dimensional coding.
* [BS] J. Buzzi and O. Sarig, [Uniqueness of equilibrium measures for countable Markov shifts and multidimensional piecewise expanding maps](https://wrap.warwick.ac.uk/id/eprint/771/), the transitive-shift theorem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

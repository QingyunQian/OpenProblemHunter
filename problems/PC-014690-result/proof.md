# A two-boost obstruction to fresh collapse noise and an exact incoming-field construction

I distinguish fresh randomness conditional on complete data from random auxiliary Cauchy data. The obstruction applies to exact realized conversions for arbitrary intersecting planes. The construction is for continuous nondemolition localization with an incoming random field.

Two exact deterministic boost conversions already determine the realized state on a parallel later cut. Conversely, an auxiliary transport model with Born-weighted stochastic input has an invertible cut map even on entangled bosonic states. Its probability of losing joint localization after time $`t`$ is bounded by $`3\sqrt{(1-\eta)/\eta}\exp(-g^2Nt/2)`$ at tolerance $`\eta`$, independent of separation.

## What exact conversion costs

Write $`S_\Sigma`$ for all data that an observer must convert, on a common realization. Suppose for every two nonparallel inertial simultaneity planes there is a known measurable map $`S_{\Sigma'}=F_{\Sigma'\Sigma}(S_\Sigma)`$ almost surely. The map can depend on the physical protocol, but cannot use an extra draw or an unknown segment of the realization.

For parallel initial and later planes $`A,B`$, choose one tilted spacelike plane $`C`$. It intersects both. A Lorentz change about a point of the first intersection and another about a point of the second are allowed by the hypothesis. Then

```math
S_B=F_{BC}(F_{CA}(S_A))
```

almost surely. Only two null sets are involved. For continuous paths apply this at rational times. Thus even non-Markovian **fresh** noise with nondegenerate conditional law for the later state given all the initial data is impossible under this exact, all-origins version of the criterion. Equality of marginal laws is weaker. If only boosts through a single designated event are required, the second origin need not be available.

## An enlarged-data model

Here is a precise alternative which makes explicit what information must travel on the initial surface. Use a finite-mode regularization with timelike material guides in Minkowski space, including one mode at each resolved position of a body. Use their symmetric bosonic Fock space with finite total number, occupation $`n_j`$, and local nondemolition operator $`L_j=g\sqrt{n_j}`$. The guides and the following scalar field carriers transform as material data. There is no universal normal vector. Any entanglement from a prior preparation is allowed.

Attach to each inertial guide a spacelike unit director perpendicular to its tangent. Their span is a timelike sheet with proper coordinates $`(s,z)`$, guide at $`z=0`$, in units $`c=1`$. On it a classical incoming field is

```math
F_j(s,z)=Y_j(s+z).
```

It solves a null transport equation distributionally. The random potentials $`Y_j`$ have continuous paths. Every inertial spacelike plane intersects every null characteristic once, so restriction of the field to the plane supplies the whole incoming data by a deterministic pullback. One can equivalently work with potentials modulo constants. This infinite reservoir of information, even on a single cut, is essential to the example.

## Law and state

Specify a preparation with density matrix $`\rho_0`$ on a cut. Use proper origins at the crossings. On future segments the reference measure has independent standard Brownian increments for each $`Y_j`$. The unnormalized propagator across a segment of length $`s`$ and increment $`y`$ is

```math
M_j(s,y)=\exp(L_j y-L_j^2 s).
```

Weight the reference law by $`\mathrm{tr}(M\rho_0M^\dagger)`$ for the product of segment maps. Conditional matter is $`M\rho_0M^\dagger`$ divided by this trace. The Gaussian moment formula gives $`\mathbb E_0 M_j^\dagger M_j=I`$ exactly. Thus these are consistent probability laws, and the normalized state has continuous sample paths. Increments on disjoint guides commute as operators. Finite earlier localized interactions can be included as fixed local unitary gates at guide meetings, preserving consistency by successive integration in causal order. Smooth local rotations can be put in the preparation. For the test below there are no further interactions.

More explicitly, for the nondemolition stage draw a joint occupation string $`a`$ with its Born probability $`\pi_a`$ and take

```math
dY_j=2l_{ja}\,ds+dW_j,\qquad l_{ja}=g\sqrt{a_j}.
```

The $`W_j`$ are independent Brownian motions. Marginalizing $`a`$ gives exactly the trace-weighted law, including for coherent superpositions. This is a way to sample the input field, with no separate particle labels in the state update. The field on unused past characteristics can be extended by independent past increments. If an earlier preparation is modeled, start the consistent law before it. For a single particle the off-diagonal damping between distinct positions is $`e^{-g^2t}`$ in the ensemble, so $`g^2`$ can be microscopic.

## Change of initial plane

Transport the classical field by characteristics. Between the old and new crossing of each guide read its signed proper-time difference and signed potential increment. Apply $`M_j`$ with these signed arguments and normalize once. This can include positive and negative segments on different guides because $`M_j(-s,-y)=M_j(s,y)^{-1}`$ and the factors commute. At a fixed interaction include the gate or its inverse as appropriate. Equivalently go back to a common earlier cut on the finite set of guide segments and then forward. Unitaries and finite-time exponentials are invertible. Refinement and commuting spacelike swaps make this independent of the path. The normalized rule obeys the composition law, including on entangled states. It requires no inaccessible new random draw between the planes.

The two observers use the same transported probability law, not two independent preparations. Every realized field and matter history transforms by the stated map. Pushing the preparation measure forward therefore gives identical joint probabilities for the same covariantly specified record events. Conditional on the **full** incoming field the evolution is deterministic. Redrawing that field from a wavefunction alone on the tilted cut would generally give the wrong joint law. The construction supplies a fixed-protocol model and does not grant independent access to future noise for arbitrary feedback choices.

## Simultaneous and persistent localization

Let $`n=N/2`$ bosons per body occupy two well-resolved alternatives each. The four configurations place $`n`$ in exactly one mode of each pair. Their joint prior can be arbitrary. For distinct configurations $`a,b`$,

```math
\|l_a-l_b\|^2\ge2g^2 n.
```

Under the drift law for $`a`$, the posterior odds $`R_{ba}(t)=p_b(t)/p_a(t)`$ are the prior odds times a Brownian likelihood-ratio martingale. The square root is a nonnegative supermartingale with expectation

```math
\sqrt{\pi_b/\pi_a}\exp[-\|l_a-l_b\|^2t/2]
```

by the Gaussian moment formula. If $`p_a(u)\le1-\eta`$ at any $`u\ge t`$, then $`\sum_{b\ne a}\sqrt{R_{ba}(u)}\ge\sqrt{\eta/(1-\eta)}`$. Apply the maximal inequality to that sum from $`t`$ to a finite horizon, then let the horizon increase. Averaging over $`a`$ and using $`\sum_{a\ne b}\sqrt{\pi_a\pi_b}\le3`$ proves the bound in the summary. Zero prior components are omitted. Joint confidence implies both marginal confidences. The mean time after which both remain localized is bounded by integrating the minimum of one and this exponential. It scales as $`1/(g^2 N)`$ at fixed tolerance, with no dependence on $`d`$.

The two conclusions refer to different conditional information. An unobserved incoming field can supply continuous stochastic trajectories with the desired amplification. It cannot supply additional intrinsic innovations after that entire field is specified.

## Context and sources

Jones, Guaita and Bassi (Fig. 7 and Sec. IV) ask how to recover the realized state on the other plane. I isolate a composition obstruction and give an explicit continuous example under the random-Cauchy-data interpretation. The incoming classical field plays a different role from a quantum pointer field.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14690) · [arXiv 1907.02370](https://arxiv.org/abs/1907.02370) · [arXiv 1003.2774](https://arxiv.org/abs/1003.2774) · [arXiv 2507.06954](https://arxiv.org/abs/2507.06954)

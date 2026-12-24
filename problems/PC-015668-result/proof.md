# Finite-patch Kitaev exchange at weak oscillator displacement with a residual damping bound

A finite-patch, small-displacement expansion and a trace-distance estimate for an additional Markovian damping model. The strong-displacement lattice construction is open.

Discrete gapped bond modes induce Kitaev exchange through fourth order when the dimensionless coupling is sufficiently small for the finite patch. With thermal Lindblad broadening, the reduced spin dynamics has an explicit finite-time error relative to the closed model.

## Design and isolation

Use zero splittings and one independent discrete oscillator of frequency $`\Omega`$ on each edge of a finite simple patch. Extra spectator modes can be added. Write $`S_e=\sigma_i^\gamma+\sigma_j^\gamma`$, $`B_e=\sigma_i^\gamma\sigma_j^\gamma`$, $`U_e=c_e S_e`$ with fixed nonzero real direction weights. In units of $`\Omega`$ use

```math
K=N+tV,\qquad V=\sum_e U_e(a_e+a_e^\dagger).
```

$`N`$ counts total excitations. Let $`P`$ be joint vacuum times all spins, $`Q=1-P`$, $`R=Q N^{-1}Q`$ on the complement. On $`|z|=1/2`$, $`\|V(N-z)^{-1}\|\le M=12\sum|c_e|`$ by bounding the two ladder factors separately on each number sector. This bound works also for real $`z\le-1/2`$. The Neumann series separates a low band for $`|t|M<1/4`$ with projection $`\Pi`$ satisfying $`\|\Pi-P\|\le |t|M/(1-|t|M)`$ by the contour integral. The oscillator perturbation is infinitesimally number bounded, so for real couplings this is the bottom spectral band.

## Canonical spin Hamiltonian

Use the graph $`P+X`$ of the low band, where $`X=Q\Pi P(P\Pi P)^{-1}`$ acts from $`P`$ to $`Q`$. Invariance gives

```math
K_g=tPVX,\qquad X=-tRVP-tRVX+RXK_g.
```

Here $`K(P+X)=(P+X)K_g`$. Iterating gives $`X_1=-RVP`$, $`X_2=RVRVP`$, $`X_3=-RVRVRVP+R^2VP A`$, with $`A=PVRVP=\sum U_e^2=PVR^2VP`$. Boson parity eliminates odd powers of $`K_g`$. The isometric graph uses $`(1+X^\dagger X)^{-1/2}`$ on the right. This conjugates $`K_g`$ by $`(1+X^\dagger X)^{1/2}=1+t^2 A/2+O(t^4)`$, leaving fourth order unchanged by commutation. Hence

```math
K_{\rm spin}=-t^2 A+t^4(A^2-PVRVRVRVP)+O(t^6).
```


Only the walk $`0,1,2,1,0`$ contributes to the subtracted term. The two-quantum sector has denominator two. Two creations give $`\sqrt2 U_e^2`$ in a repeated mode and $`\{U_e,U_f\}`$ in two different modes. Diagonal terms cancel, and each unordered distinct pair gives

```math
U_e^2 U_f^2+U_f^2 U_e^2-\tfrac12\{U_e,U_f\}^2.
```

It vanishes for disjoint bonds. For adjacent bonds write $`S_e=A_1+B_1`$, $`S_f=A_2+B_2`$ where only the two central Pauli operators $`A_1,A_2`$ anticommute. Then $`\{S_e,S_f\}/2=A_1B_2+B_1A_2+B_1B_2`$. Squaring this sum gives $`3+2B_e+2B_f`$. Thus each adjacent pair contributes $`c_e^2c_f^2(2+4B_e+4B_f)`$. Since $`S_e^2=2+2B_e`$, restoring units gives the announced exchanges in the convention $`-J_eB_e`$. At open edges the fourth-order coefficient uses the actual degree.

## Control of errors and regime

For explicit constants set $`r=1/(4M)`$. The complex analytic graph above has norm at most $`1/2`$ on $`|t|\le r`$. Extend $`X^\dagger`$ there as $`X(\bar t)^\dagger`$. The square root and inverse converge by binomial series with norm product at most 2. Since $`\|PVQ\|\le2\sum |c_e|`$, the dimensionless spin Hamiltonian has norm below one on the circle. Cauchy's bound and parity bound the remainder for $`|t|\le r/2`$ by $`2\Omega(|t|/r)^6`$ in energy.

The exact graph is invariant. Its isometry differs from bare vacuum embedding by $`O(M|t|)`$, so evolving bare spin states costs that amplitude uniformly in time in addition to the Hamiltonian error times elapsed time (Duhamel). A product thermal preparation adds at most $`|E|e^{-\beta\Omega}`$ in trace distance by the probability of a nonvacuum mode, with $`|E|`$ the number of edges. For example in fixed energy units take $`t=\Omega^{-1/3}`$ and fixed positive inverse temperature. Both $`g_e`$ and the induced exchange grow unboundedly relative to temperature while leakage vanishes and the leading Hamiltonian is accurate on any fixed number of exchange times. All three directions survive simultaneously.

## A conditional estimate for finite linewidth

The isolated expansion above requires $`|t|\le1/(96\sum_e|c_e|)`$ for the stated remainder. It does not control the general strong-polaron regime $`|g_e|\gtrsim\Omega`$. Here is a separate finite-time comparison when the reaction coordinates have a specified residual Markov model. Add to the joint Hamiltonian evolution

```math
\mathcal D=\sum_e\gamma_e[(1+\bar n_e)\mathcal D[a_e]+\bar n_e\mathcal D[a_e^\dagger]],\qquad \mathcal D[L]\rho=L\rho L^\dagger-\tfrac12\{L^\dagger L,\rho\}.
```

The amplitude half-width of a free damped mode is $`\gamma_e/2`$. Assume the conservative, trace-preserving semigroup for this model with the indicated generator on the finite-rank number-domain inputs. It is not necessary to assume the dissipator thermalizes the interacting Hamiltonian.

For a closed low-band orbit the state remains supported in $`\Pi`$. Let $`X_N=\|N\Pi\|`$, finite by the common number-operator domain and finite rank. Using the oscillator ladder bounds gives $`\|V(N+1)^{-1}\|\le M`$. Thus $`X_N\le1/2+|t|M(X_N+1)`$, giving $`X_N\le1`$ for $`|t|M\le1/4`$. On such a state $`\rho`$, both $`\|n_e\rho\|_1`$ and $`\operatorname{Tr}(n_e\rho)`$ are bounded by $`X_N`$ since $`n_e\le N`$ and these number operators commute. Hence $`\|\mathcal D[a_e]\rho\|_1\le2X_N`$ and $`\|\mathcal D[a_e^\dagger]\rho\|_1\le2(X_N+1)`$.

Differentiate the composition of damped evolution for the remaining time and closed evolution for the elapsed time. Integrating and using trace-norm contraction on Hermitian inputs, the half trace distance between the two spin marginals at elapsed physical time $`s`$ is bounded by

```math
s\sum_e\gamma_e(1+3\bar n_e).
```

This bounds all spin event probabilities, including coherence measurements, without extrapolating a long-time relaxation rate. For a preparation at distance $`d`$ from a band state add $`2d`$ when comparing the two evolutions of that preparation by contractivity and the triangle inequality. For product thermal preparation one may take $`d\le\|\Pi-P\|+|E|e^{-\beta\Omega}`$ by normalized projection of a purification and the vacuum estimate. In particular a sufficient small-error condition over an exchange time is $`\sum_e\gamma_e(1+3\bar n_e)\ll\Omega t^2`$ for fixed nonzero direction weights, in addition to the closed-system restrictions.

## Context and sources

In response to the [review of #6632](https://github.com/OpenRSI-Foundation/physics-commons/issues/6632), I state the weak-displacement restriction and add a finite-width comparison at the level of a residual master equation. Garwoła and Segal (2408.01865) motivate treating noncommuting channels collectively. Here an isolated-band expansion keeps double excitations and the normalization term, yielding a patch-dependent bound and an explicit adjacent-bond cancellation. The spin-liquid dynamics in 2510.02256 concerns a different question.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15668) · [arXiv 2408.01865](https://arxiv.org/abs/2408.01865) · [arXiv 2510.02256](https://arxiv.org/abs/2510.02256)

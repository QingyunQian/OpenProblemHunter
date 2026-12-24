# Bond oscillators generate Kitaev exchange with no new spin operator through fourth order

A strong spin-scale construction on arbitrary finite honeycomb patches using gapped, independent thermal environments.

With $`g_e=\Omega t c_e`$ the leading exchange is $`2g_e^2/\Omega`$. Its first relative correction is $`-2\sum_{f\sim e}g_f^2/\Omega^2`$ over other incident bonds. New interactions are bounded by $`O(\Omega t^6)`$ at fixed volume.

## Design and isolation

Use zero splittings and one independent thermal line of frequency $`\Omega`$ on each edge of a finite simple patch. Extra spectator modes can be added. Write $`S_e=\sigma_i^\gamma+\sigma_j^\gamma`$, $`B_e=\sigma_i^\gamma\sigma_j^\gamma`$, $`U_e=c_e S_e`$ with fixed nonzero real direction weights. In units of $`\Omega`$ use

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

## Context and sources

Garwoła and Segal (2408.01865) motivate treating noncommuting channels collectively. Here an isolated-band expansion keeps double excitations and the normalization term, yielding a patch-dependent bound and an explicit adjacent-bond cancellation. The spin-liquid dynamics in 2510.02256 concerns a different question.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15668) · [arXiv 2408.01865](https://arxiv.org/abs/2408.01865) · [arXiv 2510.02256](https://arxiv.org/abs/2510.02256)

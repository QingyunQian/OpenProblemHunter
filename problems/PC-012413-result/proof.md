# Thermal suppression at logarithmic penalty and a final-time obstruction for full single-site Davies noise

A positive construction for the existence reading of the KMS question and a converse for universal bath protection in the usual fixed, termwise bounded-weight encoding. The converse needs no lower bound on the global mixing gap.

I exhibit a thermal bath exciting every syndrome bit for which logarithmic penalty suffices for the entire exponential schedule. For a full single-site heat-bath generator I prove a long-hold obstruction when a bounded-weight operator connects the two low states and the local energy budget is sublinear. On a rotating, exponentially small logical field followed by a hold, the final ground population is at most one half plus a vanishing error under the stated converse conditions.

## The same logical path for the two tests

Work at fixed $`\beta>0`$. Write $`\Delta=e^{-n}`$. Take

```math
H_{\rm log}=-\Delta(\cos\theta\,Z_1+\sin\theta\,X_1)
-\Delta\sum_{j=2}^n Z_j .
```

Rotate $`\theta`$ uniformly from $`\pi/2`$ to zero over time $`T=e^{2n}`$ and then hold for another $`T`$. The gap is $`2\Delta`$. In a rotating frame the first qubit has a constant transverse term of magnitude $`\pi/(4T)`$, so the excitation probability at the end is at most $`(\pi/(4T\Delta))^2`$. The other qubits remain in their ground states. Only the exponential scaling matters.

## Positive example with actual thermal transitions

Encode each bit in the simultaneous positive space of $`XXXX,ZZZZ,IIZZ`$. These independent commuting checks encode one qubit, detect every nonidentity single-site Pauli, and admit $`\bar X=X_1X_2`$, $`\bar Z=Z_1Z_3`$ (indices within a block). Replace the computational terms throughout by these representatives and add minus $`J`$ times the sum of the checks.

Couple each block to independent weak reservoirs through

```math
X_1X_3,\quad X_2,\quad Z_3,\quad X_4 .
```

Every physical site participates. These detected errors flip check subsets with binary masks $`4,2,1,6`$ in the displayed check order, and commute with both logical Paulis. In a tensor factorization of the full block space into this logical matrix algebra and its commutant, the couplings and penalty act on the syndrome factor alone. There are eight syndrome states per logical state. The detected couplings act by permutations of them up to phases. Use rates $`\kappa/(1+e^{\beta\omega})`$ for a system energy increase $`\omega`$, with fixed weak scale $`\kappa>0`$. These obey KMS. The instantaneous Davies decomposition acts only on syndromes, since couplings commute with the entire logical factor. Logical evolution is exactly isolated, even during the rotation. The syndrome populations starting from all positive follow a reversible connected classical chain in each block.

For any reversible chain, $`P_t(0,s)=\pi(s)P_t(s,0)/\pi(0)\le\pi(s)/\pi(0)`$. The probability of any wrong block at any specified time is therefore at most

```math
n[(1+e^{-2\beta J})^3-1].
```

Taking $`J=(\log n)/\beta`$ makes this vanish. Adding the isolated excitation probability proves the final-state assertion. There may be many intervening errors. The bound concerns the final population, not the probability of an entirely error-free history.

## Converse theorem for full local noise

During a terminal hold of length $`T=\exp(\Theta(n))`$, assume the physical Hamiltonian $`H`$ is static, has polynomial spectral width on polynomially many qubits and unique ground vector $`g`$ of energy zero after a scalar shift. Suppose a unit eigenvector $`e`$ has energy $`\omega=O(1)`$ above it, and a product $`P`$ of constantly many single-site Paulis has $`|\langle e|P|g\rangle|\ge c>0`$. Assume

```math
\max_{S\text{ single-site Pauli}}\|[H,S]\|=h=o(n).
```

Use all single-site Pauli couplings with independent heat-bath rates as above and no Lamb shift. Then **for arbitrary input to the hold**

```math
\langle g|\rho(T)|g\rangle\le(1+e^{-\beta\omega})^{-1}+o(1).
```

All physical couplings here are detected by any code detecting single-qubit errors. For a fixed termwise encoding of the displayed path with bounded-weight, bounded-norm representatives of the logical Paulis, the low pair is the ground state and logical bit-one flip with $`\omega=2\Delta`$. The representative of $`X_1`$ connects them and its Pauli expansion has constantly many bounded coefficients, so at least one product has constant overlap. A bounded-degree penalty with coefficient $`o(n)`$ and the $`n`$ computational terms scaled by $`\Delta`$ give the required commutator estimate. This includes noncommuting penalty terms provided the code is their penalty Hamiltonian's ground space and the encoded dynamics preserves it. The example rules out a general guarantee for such encodings against KMS noise.

## From the final time to a long window

Dephase between distinct energy spaces at entry. Davies covariance leaves the ground population unchanged by this replacement. The density operator remains block diagonal and the Hamiltonian commutator vanishes. On this algebra the observable semigroup is self-adjoint for the Gibbs inner product $`\mathrm{tr}(\sigma A^\dagger B)`$ with $`\sigma=e^{-\beta H}/Z`$, by pairing opposite frequency jumps using KMS. Its eigenvalues are $`e^{-\lambda t}`$ with $`\lambda\ge0`$ by contractivity.

Write the ground probability $`f(Tx)`$ as a sum of exponentials with coefficients of total absolute value at most $`\sigma_{\min}^{-1/2}`$ by Cauchy–Schwarz on the two spectral coefficient lists for $`\sigma^{-1}\rho(0)`$ and the ground projector. This bound is at most $`e^{p(n)}`$ for a polynomial $`p`$. For $`1/2\le x\le1`$ discard rates $`\lambda T>R=8(p(n)+n+1)`$, at cost at most $`e^{p-R/2}`$. Taylor expanding the rest at zero to degree $`D=\lceil 10R\rceil`$ costs at most $`e^p R^{D+1}/(D+1)!`$ by the real integral remainder. Thus $`f(Tx)`$ is uniformly within $`o(1)`$ of a real polynomial of degree $`D`$ and supremum at most two on this interval. The polynomial Markov inequality gives derivative at most $`8D^2`$ there. With $`W=T/[n(1+D)^3]`$, averaging over $`[T-W,T]`$ changes the final probability by $`o(1)`$. This window is exponentially long regardless of how slowly other modes mix.

## The clipped test

Let $`\rho_*`$ be the state averaged over that window. Its generator residual has trace norm at most $`2/W`$ by integration. Diagonalize $`H,\rho_*`$ jointly, using a common eigenbasis even inside energy degeneracies. Put $`p_i=(\rho_*)_{ii}`$, $`w_i=e^{-\beta E_i}`$, $`r_i=p_i/w_i`$ and $`F_i=\min(1,r_i)`$. The diagonal of the residual is a classical rate equation in this basis. Its symmetric conductances are

```math
C_{ij}=\sum_S \frac{\kappa w_i}{1+e^{\beta(E_j-E_i)}}|S_{ji}|^2 .
```

This follows by taking the diagonal of each spectral jump term on a diagonal input, so it does not assume autonomous population dynamics in a preassigned degenerate basis. Testing the residual against the diagonal contraction $`F`$ gives

```math
\frac12\sum C_{ij}(F_i-F_j)^2
\le\frac12\sum C_{ij}(r_i-r_j)(F_i-F_j)\le2/W .
```

For the energy projection $`Q`$ through $`B=\sqrt{n(1+h+\omega)}=o(n)`$, both endpoint weights on this band give $`C_{ij}\ge(\kappa/2)e^{-\beta B}|S_{ji}|^2`$ for each $`S`$. Consequently $`\|[F,QSQ]\|^2\le8 e^{\beta B}/(\kappa W)=o(1)`$ by the unnormalized Hilbert–Schmidt bound.

## Transfer to the logical pair

Replace every letter of $`P`$ by $`QSQ`$, obtaining $`P'`$. The product commutator with $`F`$ has vanishing norm by telescoping. Each uncompressed prefix of length $`l`$ acting on $`g`$ has $`H`$-norm at most $`lh`$ by the commutator bound. Hence removing the part above $`B`$ at each step changes the product on $`g`$ by at most $`\sum_l lh/B=o(1)`$. Thus $`|\langle e|P'|g\rangle|\ge c-o(1)`$.

Write $`p_g=\langle g|\rho_*|g\rangle`$. Since $`Fg=p_g g`$, the component of $`P'g`$ in the $`\omega`$ eigenspace has norm bounded below and is an approximate $`p_g`$ eigenvector of $`F`$. That eigenspace therefore contains an $`F_i\ge p_g-o(1)`$. Its population is at least $`e^{-\beta\omega}(p_g-o(1))`$. Summing it and the ground population proves the theorem by the window estimate. Neither the argument nor the example identifies a unique threshold from KMS alone.

## Context and sources

Lidar (arXiv:1904.12028, Sec. III) gives a sufficient suppression estimate using error detection. I distinguish the bath quantifiers and derive a converse using a clipped detailed-balance test on a late time window, without an assumption of global equilibration.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12413) · [arXiv 1904.12028](https://arxiv.org/abs/1904.12028)

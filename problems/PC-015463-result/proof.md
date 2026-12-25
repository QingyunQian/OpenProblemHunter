# Heralded qudit teleportation at 2/d² for every odd d at least five with d minus two auxiliary photons

A better construction under the arbitrary entangled auxiliary-state option, with a matching upper bound for bin-preserving interferometers at the minimum photon budget.

Three-port Fourier mixers and a five-bin phase pattern give $`2/d^2`$ for every odd $`d\ge5`$. For $`d=5`$ this raises $`1/15`$ to $`2/25`$ using three auxiliary photons. Every accepted record needs just a known unitary correction. This success probability is optimal when each signal mode stays in its own bin, even allowing arbitrary auxiliary modes within bins.

## Architecture

At each bin $`i`$ place three modes $`a_i,b_i,c_i`$. The two signal photons are in registers $`a,b`$, with $`b`$ half of a normalized maximally entangled pair with the receiver. Mix each triple separately with the unitary Fourier matrix of order three, choosing the single-photon amplitude from port $`s`$ to detector $`t`$ to be $`\omega^{ts}/\sqrt3`$ for $`\omega=e^{2\pi i/3}`$. Take the input port labels in the order $`a,b,c`$ starting at zero.

Let $`U`$ be a complex symmetric unitary of order $`d`$ with zero diagonal. Use the normalized resource


```math
|\chi\rangle=\sqrt{2/d}\sum_{i<j}U_{ij}
\prod_{\ell\notin\{i,j\}} c_\ell^\dagger|0\rangle.
```


The distinct omitted pairs give orthogonal Fock states, and $`\sum_{i<j}|U_{ij}|^2=d/2`$. This is one fixed pure state of exactly $`d-2`$ photons, independent of the input. Its preparation is counted as an allowed entangled resource, without a claim of deterministic synthesis from independent photons.

## A five-bin block

Index the core by residues modulo five. Set the diagonal to zero and take the off-diagonal entries to be $`z=(1+i\sqrt3)/4`$ at differences $`\pm1`$ and $`\bar z`$ at differences $`\pm2`$. Each row has squared norm one. For either separation between distinct rows their inner product is


```math
|z|^2+z^2+\bar z^2=0 .
```


Thus this symmetric matrix is unitary. Append $`(d-5)/2`$ exchange blocks of size two by direct sum. Pairing alone would leave a singleton bin in odd dimension. Here the complex phases implement orthogonality among the five rows despite overlapping supports. Dimension three cannot supply such a core, since any two rows would overlap on at most one nonzero entry and an odd perfect matching is impossible.

## Record-by-record correction

Accept exactly one detected photon in each bin. Write $`t_i\in\{0,1,2\}`$ for its port. In the incoming basis $`|i\rangle_a|j\rangle_b`$ the record has zero amplitude for $`i=j`$. For distinct indices only the resource component omitting $`i,j`$ contributes. Because the photons occupy different bins there is no extra bosonic factorial. The bra coefficient is


```math
M_{ij}(t)=3^{-d/2}\sqrt{2/d}\,U_{ij}
\omega^{t_j+2\sum_{\ell\ne i,j}t_\ell}.
```


After removing the scalar and common phase this is


```math
V_t=\operatorname{diag}(\omega^{-2t_i})\,U\,\operatorname{diag}(\omega^{-t_j}),
```


a unitary for every output string. Contracting with the shared pair sends a column of input amplitudes to the same scalar times $`V_t^{\mathsf T}/\sqrt d`$ applied to the column. Consequently the receiver uses $`(V_t^{\mathsf T})^\dagger`$ up to phase. The mapping is proportional to the identity after correction even on half of an entangled input. The individual probability is $`2/(d^2 3^d)`$, independent of the state. All $`3^d`$ records together give $`2/d^2`$, a factor $`(d+1)/d`$ over the cited odd-dimensional scheme. Extra budget can be parked in known spectator modes.

## Converse for the whole bin-preserving class

Allow any number of auxiliary modes, any state of $`d-2`$ photons in them, and arbitrary passive mixing within each bin. Each register contributes one signal mode per bin. A known choice of input bases and permutations is harmless. There are $`d`$ photons at the sender. Any record missing bin $`i`$ annihilates the entire input row $`i`$ because occupation of that bin is conserved. A heralded identity channel on the full qudit is impossible for such a record. This remains true if one groups fine records, since the Choi matrix of a successful corrected identity is rank one, forcing every positive summand onto that same ray.

Hence success requires one photon per bin. Evaluate this event with maximally mixed input, so the two incoming signal labels are independent and uniform. Its probability is unchanged if the interferometers are removed. Only resource occupations with one photon on each of exactly $`d-2`$ distinct bins can work. For each such occupation exactly two ordered signal pairs fill the holes, out of $`d^2`$. The event projector is diagonal in occupation, so even coherent resources give probability at most $`2/d^2`$. This proves optimality in the stated class. The argument does not upper-bound general mixing across bins.

## Exact checks

The script stores $`4U`$ over the integer span of $`1,i\sqrt3`$, checks the core and extensions through dimension 31, and independently sums the assigned port phases for all 243 and 2187 records in dimensions five and seven. The direct-sum and record arguments cover all odd dimensions at least five.

## Context and sources

Bharos, Markovich and Borregaard give the even-dimensional pairing method. Üstün et al., Protocol III.3, Eq. (15) and Table II of arXiv:2505.16816, obtain $`2/[d(d+1)]`$ by embedding odd dimension in the next even dimension. I replace the matching on five bins by a complex symmetric zero-diagonal unitary and prove the restricted converse.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15463) · [arXiv 2505.16816](https://arxiv.org/abs/2505.16816) · [arXiv 2401.15066](https://arxiv.org/abs/2401.15066) · [arXiv 1911.10006](https://arxiv.org/abs/1911.10006)

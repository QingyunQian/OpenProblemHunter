# A rank-one quantile degeneracy for elastic and Clifford circuits with a Pauli probe

**Partial result**. Degenerate rank-one comparison only. The random circuit matches Haar in averaged two-copy quantities. The many-component concentration problem for a chaotic local operator is open.

For the chosen $`X_s X_t`$ each realization of either evolution has a single nonzero Schmidt value. Its one-point norm distribution has median one and zero width even with ballistic spread. This gives no bound when many Schmidt values are present. For the alternative $`X_u`$ the rank is at most two at **all** times. One step gives rank two with both normalized component norms still one. Two steps already produce distinct opposite-side norms. The proof gives the two weights for arbitrary repeated encounters.

## Protocol and normalization

Take even $`N`$, four qubits $`(s,u;t,v)`$ per cell, and $`X_sX_t`$ at cell $`N/2`$. Split after that cell. Run $`m=\lfloor N/8\rfloor`$ local steps. We describe conjugations in the order in which they act on the operator, so the state unitary can be obtained by taking the adjoint of their product. A step consists of a bounded number of disjoint nearest-cell or on-cell layers, padded to a common depth if necessary. In a tied singular subspace use the real Hermitian Pauli basis in lexicographic order projected onto the left singular space, Gram–Schmidt, then the paired right vectors. This convention is immaterial below.

## An elastic interacting circuit

At each cell scatter the right and left registers by the diagonal gate

```math
D(s,u;t,v)=(-1)^{sv+ut}\exp(i\sqrt{2}\,uv).
```

Stream the right register one cell to the right and the left one to the left, turning around at the ends without moving on the reflection step. Swap each right register with the next left register, then interchange the registers within each cell. The cross swaps commute and can be split by parity.

This is integrable in the factorized-scattering sense. Each labeled trajectory is known in advance. Its internal bits are preserved, and every history amplitude is the product of the two-body phases along the trajectories with no diffraction. In the moving frame all collisions commute, including those sharing a label. The interaction is genuine, e.g. fixing $`u=t=0`$ implements a controlled sign on $`s,v`$, entangling a product of plus states. On the unfolded ring of $`2N`$ registers (right track followed by reversed left track), the sums of $`Z`$ on the first bit times its translate by $`r`$ are commuting conserved charges for $`1\le r<N`$. They are independent by Pauli orthogonality, and each fixed $`r`$ has bounded physical range including near both ends.

Scattering sends $`X_s`$ to $`X_s Z_v`$ and $`X_t`$ to $`Z_u X_t`$. It fixes all decorations. Before reflection the two moving flips thus emit trails at offsets $`2j-m`$ and $`m-2j`$ for $`0\le j<m`$, on distinct tracks, in addition to the two flips at $`\pm m`$. The number of occupied cells in each half is extensive. The irrational phase never needs to be rounded.

## A Clifford ensemble matching two-copy averages

Take one alternating brick layer per step, each two-cell gate an independent uniform Clifford on eight qubits. The comparison here uses equality of the averaged two-copy channel to independent Haar gates at every depth, which does not establish chaos of a local operator. Pauli twirling first kills $`P\otimes Q`$ for different unsigned strings by character orthogonality. Clifford conjugation is transitive on nonidentity Paulis up to sign (local axis rotations, CNOT elimination and swaps suffice). Thus $`P\otimes P`$ for nonidentity $`P`$ averages to the uniform sum over all such pairs divided by their count. By Pauli completeness it is a linear combination of swap and identity. These two invariants are fixed and the group average is an orthogonal projection, hence exactly the Haar twirl. Independence composes these identities. This includes averaged state purity and infinite-temperature four-point spreading diagnostics. It does not imply Haar behavior at every copy number.

For an explicit velocity check put $`q=16`$. Conditional on the input, the rightmost occupied bond's output occupies its right site with probability $`p=q^2/(q^2+1)`$ by counting nonidentity two-site Paulis. At the next brick layer the center of the bond containing the right endpoint moves by $`+1`$ in this event and $`-1`$ otherwise. The fresh trials have constant conditional probability, hence are independent along that front. The displacement divided by $`m`$ tends in probability to $`2p-1`$, up to a bounded endpoint offset. Reflection gives the left front. Neither can reach an end. Thus even a test conditioning on extensive spread of the two endpoints has the same answer.

## Quantiles

In both evolutions every realization gives one signed Pauli tensor. Each restriction has normalized Hilbert–Schmidt norm one and operator norm one. The sole nonzero Schmidt value is one and the empirical law is exactly $`\delta_1`$. This holds also after arbitrary final on-cell basis rotations. No extrapolation from moderate sizes is involved.

## Dependence on the probe

Writing $`\theta=\sqrt2`$, conjugating $`X_u`$ by the diagonal collision leaves a factor $`Z_t`$ on the left-moving track. Conditioned on $`v=0,1`$, the two operators on the right-moving track are $`X_u`$ and $`\cos\theta X_u\pm\sin\theta Y_u`$ respectively, with the sign set by conjugation convention. After one stream these tracks lie on opposite sides of the specified cut for a sufficiently long chain. The two conditional projectors dressed by $`Z_t`$ are orthogonal with normalized squared norm $`1/2`$. The right-hand Gram matrix has ones on the diagonal and $`\cos\theta`$ off diagonal. Hence the squared Schmidt weights are $`(1\pm\cos\theta)/2`$, both nonzero. The right singular directions are the normalized sum and difference of two equatorial Paulis. Each normalized direction is itself an equatorial Pauli. Their partners are $`Z_t`$ and $`Z_t Z_v`$. All four therefore have operator norm one in the normalized Hilbert–Schmidt convention. The first step changes rank but leaves both norm distributions concentrated at one.

### Exact all-time reduction

Follow the register that initially carried $`u`$. Let $`m_r`$ count its encounters with each other register $`r`$ up to the observation time, and let $`t_r,v_r`$ denote that partner's first and second bits. This notation also works after reflection because the collision is symmetric under interchange of registers. Only collisions with the marked label contribute to the phase difference for the flip. In the final register order the evolved operator is
```math
|1\rangle\langle0|_u\;\prod_r Z_{t_r}^{m_r}e^{i\theta m_r v_r}+\mathrm{h.c.}
```
up to complex conjugation, with identities suppressed and $`v_r`$ in the exponent the one-projector. Every factor is on one side of any cell cut. This proves rank at most two for arbitrary times, including repeated collisions.

More precisely let $`J`$ be the partners across the cut from the marked bit. Absorb their mean phase and all same-side phases into the raising matrix. Its Hermitian cosine and sine quadratures are orthogonal unitary operators. On the opposite side they multiply a common diagonal sign times respectively $`\cos W`$ and $`\sin W`$, where $`W=\theta\sum_{r\in J}m_r(v_r-1/2)`$. These are orthogonal by bit complementation. The two squared weights (omit zeros) are
```math
p_\pm=\tfrac12\left(1\pm\prod_{r\in J}\cos(\theta m_r)\right).
```
The opposite-side component norms are $`\max|\cos W|/\sqrt{p_+}`$ and $`\max|\sin W|/\sqrt{p_-}`$. For two pre-reflection steps the first two partners finish at offsets $`-2,0`$ with one encounter each. Those norms now equal $`\sqrt{2/(1+\cos^2\theta)}`$ and $`\sqrt{2}`$. Thus a change in norms is possible even at fixed rank two. No large-rank concentration conclusion follows.

## Context and sources

[Nahum, Vijay and Haah, arXiv:1705.08975, Sec. II.C](https://arxiv.org/abs/1705.08975) already explain single-string Pauli evolution and the agreement of the Clifford and Haar averages. [arXiv:2005.14243](https://arxiv.org/abs/2005.14243) groups Clifford with integrable dynamics for local operators and notes order-one OTOC variance. A Pauli probe compared with a Pauli test has commuting or anticommuting signs in each realization. When the two signs are nearly balanced the normalized OTOC has small mean but variance near one. The rank-one result is fully compatible with that distinction.

I found no earlier Commons solution. The LOE paper motivates the statistic. I use the random-circuit spreading framework of Nahum, Vijay and Haah. The comparison pairs it with a specific integrable interacting scatterer and the very same initially local involution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5662) · [arXiv 2603.05656](https://arxiv.org/abs/2603.05656) · [arXiv 1705.08975](https://arxiv.org/abs/1705.08975)

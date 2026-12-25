# Both entropy orderings for specially prepared states on the same pair of exchange chains

An existence example for specially prepared states on a matched exchange pair. The theorem on bounded-range integrals is a limited diagnostic of nonintegrability. It does not imply chaotic dynamics or isolate the three charges.

For the specified partial-cell cut the singlet-minus-commuting mean entropy in nats is $`1-2\log 2`$ in one preparation. The reviewer's alternative choice of the cell vector $`b`$ gives $`2\log 2-1`$ at unchanged exchange, spectrum and cut. More strongly, on the *original fixed pair of Hamiltonians* a family of initial cell products gives $`w\log 2-(1-w)(2\log 2-1)`$ for $`0\le w<1`$, with exactly matched energy distributions between the two chains for each $`w`$. Both sector Haar predictions have the same extensive and constant terms. The Hamiltonians are related by a repeated one-cell unitary commuting with all cell swaps. Every one-cell operator commuting with $`h`$ gives a conserved sum, an algebra of dimension $`254^2+2=64518`$ including a noncommuting SU(2) set even in the commuting-charge chain. Neither sign can be assigned to the charge type.

## Matched dynamics

Use $`M=N/4`$ cells, local dimension $`D=256`$. Write $`P_i`$ for exchange of the two entire adjacent cells $`i,i+1`$. In both chains take

```math
H=\sum_i g_i P_i+\sum_i h_i,\qquad h=|a\rangle\langle b|+|b\rangle\langle a|.
```

Here $`h_i`$ is the same cell field everywhere. Take nonconstant nonzero $`g_i`$ of zero sum, for example alternating $`1,-1`$ for even $`M`$, and for odd $`M`$ append $`1,-1/2,-1/2`$ to alternating pairs. No term extends beyond eight physical sites. The field and bond norms and even the full spectra match by a cellwise basis change.

* For the noncommuting charges put singlets on first qubits of sites 1,2 and 3,4 of the cell. For the second qubits choose $`0000`$ in $`a`$ and $`1000`$ in $`b`$. These two vectors are singlets, and both with their superpositions factor across the middle cut of the cell.
* For the commuting charges use the four onsite Bell labels $`0,1,2,3`$ in any fixed order. They are simultaneous eigenvectors of $`XX,YY,ZZ`$ with each column balanced. Put $`a=0123`$ and $`b=3120`$ in this notation. Both have the three zero charges. Their two left restrictions and their two right restrictions are separately orthogonal.

Swaps commute with collective generators and each field acts within the requisite sector. Start in $`a^{\otimes M}`$ in both chains. The exchange sum annihilates every identical cell product and commutes with the field sum. The evolved state is exactly $`(\cos t\,a-i\sin t\,b)^{\otimes M}`$. Its mean energy is zero with variance $`M`$. The infinite-temperature mean in each target sector is also zero: all swaps have equal mean by permutation invariance and the off-diagonal field has zero trace in the sector by the untouched second-qubit basis or the Bell basis. The selected energy density is sharply central even though these initial states are special.

Take $`N_A=4l+2`$, $`N_A/N\to f\in(0,1/2)`$, with the indicated placement. The singlet trajectory has zero cut entropy and the other has binary entropy $`H_2(\sin^2 t)`$. The period mean is $`2\log 2-1`$ by differentiating the beta integral for the moment of $`\sin^2 t`$. No interchange of a large-size limit and time averaging is needed. Changing the microscopic cut can change the order-one answer. For instance two complete cell boundaries give zero in both chains.

## Reversing the ordering and holding the pair fixed

First, as pointed out in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7145#issuecomment-8060495310), change the **field vector** $`b`$ in each Hamiltonian. Use second-qubit strings $`0000,1001`$ for $`a,b`$ in the singlet cell, and Bell strings $`0123,1023`$ in the commuting cell. The singlet pairs stay in place and both Bell strings are permutations of all four labels. The singlet superposition now has two orthogonal alternatives on each side. The Bell product superposition factors on the unchanged right half. Thus the same exchange, spectrum and cut give $`2\log 2-1`$.

For either construction map one orthonormal pair $`a,b`$ onto the other by a unitary $`V`$ extended to the whole cell. Then $`V^{\otimes M}`$ intertwines the two Hamiltonians because it commutes with every cell swap. The mid-cell cut does not preserve this equivalence of entropies. Both chains also conserve every $`\sum_j A_j`$ with $`[A,h]=0`$. The field eigenvalue multiplicities are $`1,1,254`$, so the real Lie algebra of Hermitian generators with bracket $`i[A,B]`$ has dimension $`1+1+254^2=64518`$ counting identity. Pauli operators supported on any two-dimensional subspace of the null space already supply an extra SU(2) triple in the chain with the prescribed commuting charges. This comparison concerns specially chosen states in two selected sectors of systems with large shared symmetries.

Now return to the original fields **without changing them**. In each cell prepare
```math
\sqrt{1-w}\,a+\sqrt w\,d,\qquad 0\le w<1.
```
For the singlet choose the same first-qubit singlet pairs and take the second-qubit part of $`d`$ to be $`(0101+1110)/\sqrt 2`$ in string notation. For the commuting case take Bell string $`0213`$. These states lie in the prescribed sectors. Each new half-string is orthogonal on its own side to both old half-strings. Also $`h d=0`$. Every time-evolved cell therefore splits across the cut into two Schmidt blocks of fixed weights $`1-w,w`$. The first block follows the old motion, the second remains fixed and carries entropy $`\log 2`$ in the singlet and zero in the other chain. In both chains the spectral weights at field energies $`+1,-1,0`$ are $`(1-w)/2,(1-w)/2,w`$. Permutation symmetry removes the exchange energy throughout, so the total energy distribution is the same convolution of these weights in both systems, with variance $`M(1-w)`$. Initial entropies stay bounded independently of size.

The binary mixing entropy cancels between chains. Thus
```math
\overline{S_s-S_c}=w\log2-(1-w)(2\log2-1).
```
The zero is at $`w=(2\log2-1)/(3\log2-1)`$. This gives both signs with positive extensive energy variance. It also explains why the sector Haar difference below misses the leading difference away from that zero.

## Why these exchange chains lack a tower of local integrals

Here are details to distinguish the construction from a chain of isolated driven cells. For arbitrary fixed cell dimension $`D\ge2`$ and nonconstant, nonvanishing couplings, every conserved sum of bounded-range densities on a sufficiently large ring is exchange energy times a scalar, plus a collective one-cell generator commuting with $`h`$, plus a scalar. Position dependence is allowed. Grouping any bounded physical interval into cells preserves bounded range.

Expand in identity and traceless matrices, assigning a string to its shortest interval with nonidentity endpoints. Use $`k`$ for the largest occupied range and take $`M>2k+2`$. The traceless exchange tensor is $`P-I/D`$, the Casimir of the trace pairing on $`\mathfrak{sl}_D`$. Write $`B(X)=[P,1\otimes X]=[X\otimes1,P]`$. It belongs to the two traceless factors and is injective on traceless matrices. In units of the bond product write the top density on $`[i,i+k-1]`$ as $`g_i\cdots g_{i+k-2}q_i`$.

For $`k\ge2`$ the range $`k+1`$ commutator says

```math
B_{\rm left}q_{i+1}=B_{\rm right}q_i,
```

where the respective end letter is split by $`B`$. For $`k\ge3`$, the first two letters on the right must be in the image of $`B`$, since splitting the last letter is injective and leaves those first two alone. Hence $`q_i=B_{\rm left}q'_i`$. Cancelling this split gives the same equation one length shorter, down to length two. In particular there are no identity letters left. At length two contract with the trace pairing. Up to a uniform choice of sign this says

```math
q_{i+1}([x,y],z)=q_i(x,[y,z]).
```

For clarity, this forces the ordinary invariant form even without assuming translation invariance. Setting $`y=z`$ shows $`q_{i+1}([x,y],y)=0`$, so its representing map $`T`$ in the second slot satisfies $`[y,Ty]=0`$ for every $`y`$. For regular diagonal $`y`$ its image is diagonal. Polarization gives $`[H,TE_{ab}]=[TH,E_{ab}]`$ for every traceless diagonal $`H`$, so $`TE_{ab}=c_{ab}E_{ab}+H_{ab}`$ with $`H_{ab}`$ diagonal. The root differences of $`TH`$ are the corresponding differences of $`H`$ multiplied by $`c_{ab}`$. Addition of roots shows all coefficients are a common $`c`$ (for $`D=2`$ use opposite roots). Applying the polarized identity to pairs of distinct matrix units after subtracting $`cI`$ forces all diagonal remainders to commute with every other matrix unit, hence to vanish. Thus each form is scalar and the recurrence equalizes the scalars.

It follows that the only possible top term is a common coefficient times the bond product times

```math
C_{i,k}=[\cdots[[P_i,P_{i+1}],P_{i+2}],\ldots,P_{i+k-2}],
```

with $`C_{i,2}=P_i-I/D`$. This family obeys the splitting recurrence by Jacobi and disjoint commutation. It also commutes with the summed uniform field.

For $`k\ge3`$ consider the range $`k`$ strings missing precisely interior site $`i+j`$, $`1\le j\le k-2`$. The coefficient from the top term, after dividing by the bond product and projecting onto the shorter $`C`$ on the ordered remaining sites, is

```math
c(a_jg_{i+j}-a_{j-1}g_{i+j-1}),\quad
a_0=a_{k-2}=2,\quad a_s=1\quad(0<s<k-2).
```

To verify the contraction use normalized partial trace on the missing site. Only swaps incident there can contribute. For the outermost pair $`[P,[P,Q]]=2(Q-PQP)`$ gives the factor two. For an interior pair strip the disjoint exterior brackets by Jacobi and use the four consecutive legs with swaps $`P,Q,R`$. The local expression is $`[Q,[[P,Q],R]]`$. Tracing out the left leg of $`Q`$ gives $`[P_{13},P_{34}]`$ on legs $`1,3,4`$ and tracing its right leg gives $`-[P_{12},P_{24}]`$ on $`1,2,4`$. This follows by expanding the permutations and deleting the traced label from its cycle (a nonfixed deletion carries $`1/D`$). Outer brackets on either side can be restored since they avoid the traced pair. At $`k=3`$ drop scalar pieces. The check file also tests these identities in the permutation algebra.

A shorter density can contribute only by splitting an endpoint of range $`k-1`$. Denote its coefficient along the ordered shorter $`C`$ with the corresponding single hole by $`X_{i,j}`$, again stripping its own bond product. Projection after splitting reads off this coefficient exactly, since $`B^\dagger B`$ is scalar on the irreducible traceless adjoint representation and the split of $`C`$ gives the longer $`C`$. Components with extra holes cannot contribute. With $`X_{i,0}=X_{i,k-2}=0`$ the remaining terms are $`X_{i+1,j-1}-X_{i,j}`$. Sum these equations at **fixed missing site** $`m=i+j`$ over $`j=1,\ldots,k-2`$. The shorter terms telescope. The result is

```math
c(g_m-g_{m-1})\sum_{s=1}^{k-2}a_s=0.
```

Some adjacent strengths differ, excluding any such top term. At range two subtract a multiple of the conserved exchange sum. At range one the bond commutators force equal traceless generators on all cells, and the field then requires their commutation with $`h`$. This proves the stated nonintegrability diagnostic.

## Haar comparison

Let $`a=N_A,b=N-a`$ in this paragraph only. For a Haar vector in a sector of projector $`\Pi`$ and dimension $`d_s`$, the reduced state concentrates about $`\sigma_A=\mathrm{tr}_B\Pi/d_s`$. The swap second moment bounds the mean trace-norm deviation by $`\sqrt{4^a\mathrm{tr}\sigma_B^2}\le4^a/\sqrt{d_s}`$, exponentially small at fixed $`f<1/2`$ since both sectors have polynomial codimension factors relative to $`4^N`$. Entropy continuity makes the resulting mean error $`o(1)`$.

In the commuting case the eigenvalue relative to the maximally mixed state for a string with counts $`n_i`$ is

```math
4^a\frac{b!}{\prod_i(N/4-n_i)!}\frac{(N/4)!^4}{N!}.
```

Counts under the reduced ensemble are multivariate hypergeometric. In the singlet case the analogous ratio for first-spin total $`j`$ is $`2^a m_b(j)/[(2j+1)m_N(0)]`$, with weight $`m_a(j)m_b(j)/m_N(0)`$ and $`m_b(j)=\binom b{b/2-j}(2j+1)/(b/2+j+1)`$. The second qubits are maximally mixed. Stirling expansion of the log ratios gives $`-\tfrac32\log(1-f)`$ minus respectively $`2\sum_i(n_i-a/4)^2/b`$ and $`2j(j+1)/b`$, up to mean $`o(1)`$. The central expansion is uniform to vanishing error up to deviations $`\sqrt N\log N`$, with exponentially small tails in $`\log^2 N`$ by the binomial or hypergeometric bounds. Both quadratic numerators before multiplying by $`2/b`$ have mean $`3ab/[4(N-1)]`$ by sampling without replacement or by the singlet two-spin expectation. Both predicted entropies are therefore

```math
a\log 4+\tfrac32[\log(1-f)+f]+o(1).
```

Their difference is $`o(1)`$ whereas the original trajectory difference at zero added weight is negative of order one. Absence of an extensive hierarchy of finite-range charges does not itself control the weight on exceptional orbits.

## Context and sources

The non-Abelian Page comparison of arXiv:2209.14303 and the review arXiv:2306.00054 motivate the comparison. I use the absence-of-local-charges diagnostic familiar from arXiv:2307.16703 and 2411.02163, deriving a separate arbitrary-cell-dimension proof here. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2261) · [arXiv 2306.00054](https://arxiv.org/abs/2306.00054) · [arXiv 2209.14303](https://arxiv.org/abs/2209.14303) · [arXiv 2307.16703](https://arxiv.org/abs/2307.16703) · [arXiv 2411.02163](https://arxiv.org/abs/2411.02163)

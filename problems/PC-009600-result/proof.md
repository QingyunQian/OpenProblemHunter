# Conditional purity weights for factorizations and an exact resonance degeneracy

A conditional weighting rule for finite ordered tensor structures. Linear weighting is an axiom. Finding a physical principle that fixes the odds among inequivalent orbits remains open.

Time-averaged product-state purity gives density ratio $`16/15`$ in a resonant example only, using $`3-0=4-1`$. For a product energy table with no repeated nonzero gaps every assignment scores $`2(d+e)/[(d+1)(e+1)]`$, or $`5/6`$ for two by three. The covariant commutant obstruction is known. Powers $`R^\alpha`$, $`\alpha>0`$, give the same ranking but in general different odds.

## The space and the axiom

Let $`D=de`$, $`d,e>1`$. An ordered factorization is a unitary identification $`F:\mathbb C^d\otimes\mathbb C^e\to\mathcal H`$ modulo right multiplication by local unitaries. Equivalently it specifies two commuting full matrix algebras generating the full algebra. Give this compact quotient the normalized pushforward $`\mu`$ of Haar measure, uniquely invariant under all changes of global frame. If dimensions coincide and ordering is immaterial one can push the result further through interchange.

Consider the principle that a decomposition has more weight when **a larger volume of independent preparations preserves purity for longer**. Use invariant product volume on pure rays of the proposed factors and uniform time on $`[0,T]`$. An exact implementation of linear weighting defines

```math
R(F)=\lim_{T\to\infty}\frac1T\int_0^T\int \operatorname{tr}[\rho_S(t;F,a,b)^2]\,da\,db\,dt,\qquad
d\nu_H(F)=\frac{R(F)d\mu(F)}{\int R\,d\mu}.
```

Here $`\rho_S`$ is obtained by applying $`F^\dagger e^{-itH}F`$ to $`a\otimes b`$ and tracing out the second factor. Equivalently draw a purity-loss tolerance uniformly in $`[0,1]`$ and count the volume passing it. This is a robustness preference over the surroundings of special preparations, so an isolated exact pointer need not decide it. It is also the unique maximum of

```math
\int\log R\,d\nu-D_{\rm KL}(\nu\Vert\mu)
```

by subtracting the divergence from $`\nu_H`$. The entropy term penalizes additional selection beyond the stipulated dynamical score. No measurement is required to define the two-copy purity.

## A finite resonance calculation

Let $`S_F,E_F`$ be the system and environment swaps on two copies in the physical basis. Then

```math
B_F=\frac{(I+S_F)(I+E_F)}{d(d+1)e(e+1)},\quad
R(F)=\operatorname{tr}\left[S_F\sum_\lambda P_\lambda B_F P_\lambda\right],
```

where $`P_\lambda`$ are the distinct spectral projections of $`H\otimes I+I\otimes H`$. The product Haar second moment is the product of normalized symmetric projectors, by unitary invariance on each symmetric square. Purity is the expectation of the system swap. Integrating the finite sum of phases leaves precisely the indicated blocks, including resonances. This proves existence, continuous dependence on $`F`$, local-basis independence, invariance under energy shifts and nonzero energy rescaling, and covariance under simultaneous conjugation. The normalizer is between $`1/\min(d,e)`$ and one. Infinite-time resonance weights can jump at a spectral degeneracy. A finite time prescription replaces the equality filter by the integrated phase factor if a physical duration is available.

## Two interacting pointer structures

Take a nondegenerate six-level Hamiltonian with energies $`0,1,2,3,4,7`$. Identify its eigenvectors as the cells of one of these product tables, giving two ordered factorizations:

```math
\begin{pmatrix}0&1&2\\3&4&7\end{pmatrix},\qquad
\begin{pmatrix}0&1&2\\4&7&3\end{pmatrix}.
```

Either system basis state remains a product with every environment state forever. Both interactions are genuine since the row differences depend on the column. For a general two-row table with $`e`$ columns denote the multiplicities of the row differences by $`m_\delta`$. The system off-diagonal picks up the factor $`\sum_j p_j e^{it\delta_j}`$ with random environment populations $`p_j`$. The time and Haar mean of its squared modulus is

```math
K=\frac{e+\sum_\delta m_\delta^2}{e(e+1)},
```

since $`E[p_i p_j]=(1+\delta_{ij})/[e(e+1)]`$. Averaging the system populations gives $`R=1-(1-K)/3`$. The tables yield $`8/9`$ and $`5/6`$, respectively. The first table has the exact resonance $`3-0=4-1`$. Because of this resonance their density ratio is $`16/15`$, also the limiting probability ratio for equal-volume shrinking neighborhoods. Individual points have zero Haar mass.

## What cannot be selected

For any rule covariant under a global basis change, $`\nu_H`$ must be invariant under each $`U`$ commuting with $`H`$. Thus no such rule can give unequal weights to regions related by these unitaries. A deterministic selector would need a factorization fixed by the full commutant. The stabilizer of an ordered factorization consists of the local unitaries in that factorization: every automorphism of a full matrix algebra is inner, and after undoing that action the remaining unitary commutes with the first factor. Its maximal torus dimension is $`d+e-1`$, including the common-phase redundancy. But the commutant of even a nondegenerate Hamiltonian contains a torus of dimension $`de>d+e-1`$. This excludes the selector for every $`H`$.

Symmetry also cannot fix relative weights between inequivalent orbits. The densities proportional to $`R^\alpha`$ for any $`\alpha>0`$ have the same invariances and ranking and different odds in the example. Thus the stated linear robustness axiom has physical content beyond covariance. If extra intrinsic data such as an initial state are specified, the compulsory invariance group shrinks to their joint stabilizer.

## General pointer tables and the exact role of resonances

Write $`E_{ij}`$ for a Hamiltonian diagonal in a product basis. In the swap expansion for the purity, the four indices $`i,k`$ and $`j,l`$ supply an oscillatory phase with frequency
$`E_{ij}-E_{kj}-E_{il}+E_{kl}`$ and averaged population weight
$`(1+\delta_{ik})(1+\delta_{jl})/[d(d+1)e(e+1)]`$. The terms $`i=k`$ sum to $`2/(d+1)`$ and those with $`j=l`$ sum to $`2/(e+1)`$. Their intersection is $`4/[(d+1)(e+1)]`$. Write $`N_{\rm rect}`$ for the number of ordered zero-frequency rectangles with both pairs distinct. Inclusion and exclusion gives the exact rule
```math
 R=\frac{2(d+e)}{(d+1)(e+1)}
    +\frac{N_{\rm rect}}{d(d+1)e(e+1)} .
```
Four ordered rectangles arise from one resonant two-by-two block. The first table has four and the second zero. Distinct energies with no repeated nonzero gaps imply zero rectangles for every arrangement. The rule then loses all preference within this family. The example does not establish a generic preference between pointer tables.

## Context and sources

[Stoica, arXiv:2401.01793, Eqs. (4)–(11)](https://arxiv.org/abs/2401.01793) gives the commutant and torus-dimension obstruction. It is included as background. [arXiv:2312.13386](https://arxiv.org/abs/2312.13386) already uses the long-time average of an algebraic out-of-time-order correlator to minimize scrambling over partitions. Here the score averages subsystem purity over product inputs and the proposal is a density on the quotient, retaining all two-copy resonances. The functionals have different instantaneous tests. For equal factors a swap preserves every product purity but carries an operator of the first algebra entirely to the second, where it can fail to commute with a second-algebra test operator. No uniqueness of this choice of odds is claimed.

The setting of competing classical decompositions is from 2403.10895 and 2005.12938. The ambiguity question also relates to 2512.07468. I give a normalized measure directly on decompositions, a resonance formula and a commutant obstruction. I found no earlier submission on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9600) · [arXiv 2403.10895](https://arxiv.org/abs/2403.10895) · [arXiv 2005.12938](https://arxiv.org/abs/2005.12938) · [arXiv 2512.07468](https://arxiv.org/abs/2512.07468)

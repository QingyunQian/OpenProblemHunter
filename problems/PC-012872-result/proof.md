# Strict high-precision optimality of the complete graph for two-copy designs

The first relative-CP hitting time as the tolerance decreases at fixed graph size, local dimension and moment order.

For two copies the complete graph eventually beats every other connected simple graph strictly. At every order it minimizes the leading coefficient of $`\log(1/\epsilon)`$, strictly against every irregular non-star. A second-moment defect gives an explicit sufficient precision threshold in all the strict cases.

## Statement and error conversion

Let $`K=K_n`$, $`n\ge3`$, $`q,t\ge2`$, $`d=q^{nt}`$. Use the Hilbert–Schmidt space on $`t`$ copies. Write $`P_{ij}`$ for a two-site twirl and $`H`$ for global Haar. For any connected simple graph set

```math
M_G=|E|^{-1}\sum_{ij\in E}P_{ij},\qquad A_G=M_G-H,\qquad \lambda_G=\|A_G\|_{2\to2}.
```

The step count $`s_G`$ in the question satisfies

```math
\left\lceil\frac{L}{-\log\lambda_G}\right\rceil\le s_G\le
 \left\lceil\frac{L+2\log d}{-\log\lambda_G}\right\rceil,\qquad L=\log(1/\epsilon).
```

We prove $`\lambda_G\ge\lambda_K>0`$, with strict inequality for every proper graph if $`t=2`$, and for every irregular non-star at any $`t`$. Thus for fixed parameters the first step ordering holds strictly for all sufficiently small errors in these cases. For $`n=2`$ there is just one graph.

Haar twirls are orthogonal projections. Their common fixed space is the range of $`H`$. Indeed edge swaps move any pair to an edge. All pair unitaries generate the full unitary group up to closure. One direct Lie proof complexifies and uses commutators of a string of traceless factors with a two-site string overlapping it in one site. Since commutators span the traceless matrices, this inductively gives all traceless-factor strings with identities elsewhere. The global phase is available too. It follows that $`0\le A_G`$ in Hilbert space order, $`\lambda_G<1`$ and $`M_G^s-H=A_G^s`$ for $`s\ge1`$.

Let $`\eta`$ be the least relative CP error. Take a Hermitian eigenoperator for $`\lambda_G`$ (use a real or imaginary Hermitian part) and decompose into positive and negative parts. On a positive input $`Y`$ the difference map is between $`\pm\eta H(Y)`$ in matrix order, so its trace norm is at most $`\eta\,\mathrm{Tr}(Y)`$ by testing the positive and negative spectral subspaces. The triangle inequality gives $`\eta\ge\lambda_G^s`$. Zero steps cannot work at $`\epsilon<1`$ by the same test on the Haar complement.

Use unnormalized Choi matrices. Their support here lies in the span of vectorized $`U^{\otimes t}`$, the support of $`J(H)`$ by continuity and full Haar support. In the decomposition into inequivalent irreducibles of dimensions $`a`$ and multiplicities $`b`$, Schur orthogonality gives blocks $`I_{a^2}/a\otimes |I_b\rangle\langle I_b|`$ up to index order. Each positive eigenvalue $`b/a`$ is at least $`1/d`$. Reshuffling preserves the Frobenius norm, so

```math
\|J(M_G^s-H)\|_{\rm op}\le\|A_G^s\|_F\le d\lambda_G^s .
```

Hence $`\eta\le d^2\lambda_G^s`$, proving both time bounds.

## A quantitative equality test

Uniformly relabel $`G`$ by $`\pi`$. Then $`\mathbb E A_{\pi G}=A_K`$. For any unit top eigenvector $`v`$ of $`A_K`$, put $`\lambda=\lambda_K`$ and

```math
B=\lambda+\mathbb E_\pi\|(A_{\pi G}-\lambda I)v\|^2/\lambda.
```

Positivity of $`\lambda`$ follows below at two copies and persists by tensoring with identities. Since $`A_{\pi G}^2\le\lambda_G A_{\pi G}`$, we have $`\lambda_G\ge B`$. If $`B>\lambda`$, strict ordering follows as soon as

```math
L\left(\frac1{-\log B}-\frac1{-\log\lambda}\right)>1+\frac{2\log d}{-\log\lambda}.
```

This test uses only a complete-graph eigenvector and the given edges. The average of the squared norm needs probabilities for at most two relabeled edges. We now rule out $`B=\lambda`$ by supposing $`M_{\pi G}v=\lambda v`$ for every relabeling.

## Two copies

The single-site Haar projections commute with every edge projection, and a missing single-site invariant annihilates every incident edge term. On sectors outside the product of the local invariant spaces the complete-graph eigenvalue is thus at most $`1-2/n`$. Inside the product, a basis consists of swap strings indexed by subsets $`S`$, one swap at each member. On equal bits the edge projection does nothing. On unequal bits it sends the local string to $`c(00+11)`$ in this basis, $`c=q/(q^2+1)`$, by taking inner products with the identity and the two-site swap. The two constant strings span global Haar. Quotient them out, retaining all nonempty proper subsets.

The resulting nonnegative matrix for $`K`$ is irreducible. One can add or remove any one site provided the old and new subsets are both proper and nonempty, by using an unlike pair. Singletons are connected through pairs. Its Perron vector has coefficients $`u_{|S|}>0`$ by permutation symmetry. Its eigenvalue strictly exceeds $`1-2/n`$ since a singleton row has that diagonal and a positive incoming term from a pair. This eigenvalue is therefore $`\lambda`$, and the lift orthogonal to global Haar gives a top vector $`v`$ after normalization. The quotient argument is valid in the nonorthogonal basis because the orthogonal complement of the fixed space is invariant.

For $`k=|S|`$ let $`e(S)`$ count internal edges. The coefficient after a step of $`G`$, ignoring the common normalization, is

```math
\frac{e(S)(u_k+2cu_{k-1})+e(S^c)(u_k+2cu_{k+1})}{|E|},\qquad u_0=u_n=0 .
```

Indeed each internal edge has two unlike predecessors and one equal predecessor. For $`k=1`$ equality to $`\lambda u_1`$ forces all degrees equal. For $`n=3`$ connected regularity already forces $`K`$. Otherwise take $`k=2`$ and common degree $`r`$. Then $`e(S^c)=|E|-2r+e(S)`$ and both multipliers are positive. Thus $`e(S)`$ is constant over pairs, forcing $`G=K`$. This also establishes positivity used above at every order, since adjoining identities intertwines both twirls.

## Arbitrary order

Write $`w_{ij}=P_{ij}v`$ and $`D_i=\sum_{j\ne i}w_{ij}`$. Suppose $`G`$ is irregular. Equality for all relabelings makes the vector sum of $`w`$ over the relabeled edges constant. Place two vertices of unequal degrees at $`i,j`$, compare with their interchange and average over all placements of the other vertices. The difference is the degree difference times $`(D_i-D_j)/(n-2)`$. Thus all $`D_i`$ are equal.

For $`n=3`$ the only connected irregular graph is a star. For $`n\ge4`$ write $`g_{ab}`$ for the adjacency entries. If all differences $`g_{ac}-g_{ad}-g_{bc}+g_{bd}`$ on four distinct vertices vanish, take an unequal-degree pair $`a,b`$ with the larger degree first. The difference $`g_{ac}-g_{bc}`$ is the same for all remaining $`c`$, hence is one. Connectivity requires $`ab`$ present. Applying the zero difference across the pairs $`(a,c),(b,d)`$ then gives $`g_{cd}=0`$. This is a star.

Otherwise place one quadruple with nonzero difference at any $`i,j,k,l`$. Take the alternating sum over interchanging $`i,j`$ and interchanging $`k,l`$ independently. Only edges between the two pairs survive. Their coefficient is the nonzero adjacency difference, giving

```math
w_{ik}-w_{il}-w_{jk}+w_{jl}=0 .
```

Consequently $`w_{ik}-w_{jk}`$ is constant over $`k\ne i,j`$ and sums to zero by $`D_i=D_j`$. All edge vectors are identical, necessarily $`\lambda v`$ by averaging. This contradicts idempotence of a projection since $`0<\lambda<1`$.

## Checks

The script compares the quotient action built column by column against the row formula for all connected labeled graphs through five sites. It also tests the four-vertex combinatorial exception independently. The argument is independent of finite enumeration.

## Context and sources

Conjecture 3 of arXiv:2510.23726 asks for the full threshold ordering. I use the spectral comparison framework of the architecture literature (arXiv:2310.19355 and 2012.05259) and the two-copy swap rule. The contributions here are strictness via the equality space, the four-label obstruction at higher order and the resulting relative-CP time comparison.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12872) · [arXiv 2510.23726](https://arxiv.org/abs/2510.23726) · [arXiv 2310.19355](https://arxiv.org/abs/2310.19355) · [arXiv 2012.05259](https://arxiv.org/abs/2012.05259)

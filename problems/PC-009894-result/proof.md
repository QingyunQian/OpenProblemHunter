# An SU(3) 27-channel test separates inverse-root anomalies from analytic charge response

A conditional dichotomy for symmetry-resolved ETH. Gives an explicit local tensor, pure zero-charge multiplet state, sharp smooth-coefficient test and a sufficient uniform bound in any rank. Does not establish a linear coefficient in a chaotic Hamiltonian.

A reduced amplitude with nonzero one-sided slope in the symmetric highest-weight density gives an $`N^{-1/2}`$ local discrepancy under all the moment constraints. Smoothness of that scalar alone does not exclude the anomaly. A uniform operator expansion analytic to first order in the charge components rules it out. Two covariant embeddings of the same irrep attain the two scales.

## A local tensor with no scalar or adjoint piece

Use fundamental qutrits. On two adjacent sites let

```math
T=\sum_{a=1}^3 |aa\rangle\langle aa|-\tfrac12 P_{\rm sym}.
```

It is supported on the six-dimensional symmetric subspace. Its partial trace is zero since the partial trace of $`P_{\rm sym}`$ is $`2I`$. In $`6\otimes\bar6=1+8+27`$ the scalar and adjoint contract nontrivially (test the identity and a one-body traceless diagonal generator summed over the two sites). Hence $`T`$ is purely in the 27. The entropy maximizer matching an interior energy and zero mean charges is invariant by group averaging and uniqueness, and gives zero.

Take $`N=r^2`$, $`r`$ a multiple of three. The irrep $`(r,0)`$ occurs, by appending singlet triples to $`r`$ symmetric sites. For $`r\ge3`$ put

```math
|\psi\rangle=3^{-1/2}\sum_a |a\rangle^{\otimes r}
```

in a single energy copy of that irrep. Its one-slot density is $`I/3`$, so every total charge has zero mean. Its quadratic Casimir is $`(r^2+3r)/3`$ with fundamental trace normalization $`1/2`$, bounding each variance by $`O(N)`$. Its energy variance is zero and all coherences persist. We require such a multiplet in the interior ETH window, a spectral hypothesis. For bounded finite-range invariant interactions even the singlet construction gives an interior-window diagnostic: a product of singlets and a symmetric cluster has energy variance $`O(N)`$ in each color branch by bounded overlap of the interaction supports with the triples, and branch mean energies agree by invariance. An actual choice of energy window must still be checked.

## Exact Wigner–Eckart normalization

The representation $`27=(2,2)`$ occurs once in $`\operatorname{End}(\mathrm{Sym}^r3)=\bigoplus_{j=0}^r(j,j)`$, obtained by successive contractions of the symmetric upper and lower indices. The pair average of $`T`$ on those slots is a nonzero intertwiner. Its diagonal in occupation numbers is

```math
D_r(n)=\frac{\sum_a n_a(n_a-1)}{r(r-1)}-\frac12.
```

Thus $`\|D_r\|=1/2`$ and the cat gives $`+1/2`$. With this normalization the energy-copy compression of $`T`$ is $`f_N D_r`$ exactly. Consequently if

```math
f_N=f(e_N,r/N)+O(N^{-1}),\qquad f(e,0)=0,
```

with uniform twice differentiable reduced function and $`e_N\to e_*`$, then

```math
\sqrt N(\overline T-T_{\rm th})\longrightarrow\tfrac12\partial_2 f(e_*,0^+).
```

A nonzero slope suffices. A zero slope throughout the window instead gives $`O(N^{-1})`$ on this sequence. These are statements about the coefficient in a fixed, bounded angular convention. They do not depend on a choice of basis within the multiplet.

## Two local consistency tests

Embed the symmetric slots in a contiguous cluster on a ring and fill the rest with singlet triples. For the translation-averaged adjacent-pair measurement only the $`r-1`$ internal pairs contribute. A cross pair has one invariant marginal, while a pair entirely outside is invariant. Thus the contracted coefficient is $`(r-1)/N`$. If instead one averages uniformly over placements, the coefficient is $`r(r-1)/[N(N-1)]`$. Both are completely positive covariant preparations. For a fixed bond the same result follows by averaging the preparations over translations. A coherent flagged purification in an invariant ancilla gives a pure isometric realization because distinct flags are orthogonal. This verifies compatibility with positivity, local tensor character and total charges, without inferring either assignment from ETH alone.

## A stronger hypothesis that suffices to exclude it

Let $`\mathcal P O`$ denote exact energy dephasing, retaining degeneracies. A sufficient charge-component ETH condition, in quadratic-form order in the bulk, is

```math
\mathcal P O=cI+b(H-E)/N+\sum_a b_a Q_a/N+R,\qquad
\pm R\preceq K[I/N+((H-E)^2+\sum_a Q_a^2)/N^2].
```

Here $`E`$ is the common mean and the coefficients are common to the two states. This is what a uniform linear Taylor approximation with bounded quadratic coefficients in the intensive generators gives: each symmetrized product is bounded by the sum of the squares by positivity of $`(X\pm Y)^2`$. For compact simple symmetry assume bounded local generators, extensive thermal variances as well as the initial bounds, and bounded local interactions. Outside any fixed intensive energy or Casimir window the probability is $`O(1/N)`$ by the moment assumptions. Take the bulk projector $`P`$ onto the joint window $`|H-E|\le aN`$, $`C_2=\sum Q_j^2\le bN^2`$ with fixed positive $`a,b`$. Here and below a fixed group with fixed finite rank is understood. The bulk bound is assumed only after compression by $`P`$.

### Coherences across the window

There is a direct estimate that also applies without a decomposition into irreducible channels. Write $`A=\mathcal P O`$, $`D=1-P`$, and purify either density matrix to $`\psi`$ with operators tensored by the identity. Put $`\chi=P\psi`$. For a fixed-support bounded observable, $`\|[Q_j,O]\|=O(1)`$ by locality of the additive charges. The spectral projections of the invariant Hamiltonian commute with all generators. Pinching is norm contractive and therefore
```math
 [Q_j,A]=\mathcal P[Q_j,O],\qquad
 \|Q_j A\chi\|\le \|A\|\|Q_j\chi\|+\|[Q_j,O]\|.
```
The projector $`P`$ commutes with each generator. Thus $`\sum_j\|Q_j A\chi\|^2=O(N)`$ from the second moments in the original state. Energy dephasing preserves the energy window exactly, even at degeneracies. The spectral Markov bound on the *output vector* gives
```math
 \|D A P\psi\|^2\le (bN^2)^{-1}\sum_j\|Q_j A\chi\|^2=O(N^{-1}).
```
Consequently $`|\langle D\psi,A P\psi\rangle|\le\|D\psi\|\|D A P\psi\|=O(N^{-1})`$. Use $`A^\dagger`$ for the other cross term. This argument never commutes $`A`$ past $`C_2`$. The exterior diagonal term costs at most $`\|A\|\|D\psi\|^2`$. The affine approximation is bounded globally and commutes with $`P`$, so replacing its bulk expectation by the full expectation also costs $`O(N^{-1})`$. The compressed remainder contributes $`O(N^{-1})`$ by the assumed form inequality. Subtracting the two full affine expectations now cancels the matched first moments. This covers coherent superpositions and mixtures alike. In the 27 channel neither an invariant constant nor a linear adjoint generator can carry the tensor, so this stronger condition forces the anomalous slope to vanish. It is a substantive extra assumption.

## Context and sources

This develops the anomalous-scaling mechanism of Murthy et al. (arXiv:2206.05310) beyond SU(2), using the distinction between representation labels and charges also relevant to arXiv:2605.30798. The explicit two-site contraction, clustered versus dispersed embeddings and wall-slope criterion are my additions. No earlier Commons solution found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9894) · [arXiv 2206.05310](https://arxiv.org/abs/2206.05310) · [arXiv 2605.30798](https://arxiv.org/abs/2605.30798)

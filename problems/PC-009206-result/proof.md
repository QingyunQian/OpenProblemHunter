# Unrestricted squashing of a Haar tensor by an operator norm criterion on its support

The random tensor test suggested on the problem card, with one Haar vertex, two observed boundary legs of dimension $`d`$, and a complementary leg of dimension $`r\le d`$. The infimum allows arbitrary quantum extensions. This does not prove the assertion for smooth gravitational duals.

With probability tending to one, $`2E_{\rm sq}=I(A:B)+O(\log\log d)=2\log d-\log r+O(\log\log d)`$. A deterministic sufficient condition involves just one centered marginal channel on the support. The error is independent of both purifying dimensions, even for highly nonuniform Schmidt spectra.

## A deterministic certificate

Suppose $`\rho_{AB}`$ is supported on the image of an isometry $`W:\mathbb C^r\to A\otimes B`$, with both output dimensions $`d`$. Let $`T(X)=\mathrm{Tr}_B W X W^\dagger`$ and suppose, for $`L\ge1`$,

```math
\|T-\mathrm{Tr}(\cdot)I_A/d\|_{2\to2}^2\le L/d
```

using Hilbert–Schmidt norms on all matrices. Then with an absolute constant

```math
2 E_{\rm sq}(A:B)\ge 2\log d-\log r-2\log(1+L)-O(\log(2+\log r)).
```

There is no restriction on the spectrum within the support.

Purify any extension to $`ABEF`$. Write the pure vector as $`(W\otimes I)|\psi\rangle_{REF}`$. The conditional mutual information equals

```math
S(AE)+S(AF)-S(E)-S(F).
```

Start in finite dimensions. In each of $`E,F`$ group positive eigenvalues of its reduced state in bins $`(2^{-i-1},2^{-i}]`$, $`i\ge0`$. Let $`I,J`$ denote the two projective measurement outcomes with joint probabilities $`p_{ij}`$ and use subscripts $`ij`$ for the normalized postselected states.

### Recovering the common classical entropy

On the cut $`AE:BF`$, measuring $`J`$ on $`F`$ yields an ensemble on $`AE`$ averaging to its original marginal. Its Holevo information is at least $`I_{\rm cl}(I:J)`$ by measuring $`E`$. Conditional on $`J`$, further measuring $`E`$ cannot increase the average pure-state entanglement across the cut, by concavity on $`BF`$. Thus

```math
S(AE)\ge I_{\rm cl}(I:J)+\sum p_{ij}S(AE)_{ij}.
```

The same inequality holds for $`AF`$ by reversing the order. Keeping both classical terms is essential since the label entropies can be arbitrarily large.

### Purity on a bin

The normalized marginal on $`E`$ has operator norm at most $`2^{-i}/p_{ij}`$, by positivity and summing the unnormalized marginals over $`j`$. Likewise for $`F`$. The depolarizing and centered parts of the output on $`AE`$ are Hilbert–Schmidt orthogonal. Tensoring the centered map with an identity leaves its Hilbert–Schmidt norm as a superoperator unchanged. Purity of $`REF`$ within a bin now gives

```math
\mathrm{Tr}\,\rho_{AE,ij}^2
\le d^{-1}\mathrm{Tr}\,\rho_{E,ij}^2 + (L/d)\mathrm{Tr}\,\rho_{RE,ij}^2
\le (1+L)2^{-\min(i,j)}/(d p_{ij}).
```

The same holds on $`AF`$. Use entropy at least minus log purity, $`S(E)\le\mathbb E I+1`$ and the analogous bound for $`F`$. Combining gives

```math
I(A:B|E)\ge 2\log d-2\log(1+L)-2-\mathbb E|I-J|-2H(I|J)-2H(J|I).
```


### Why side information of arbitrary size is harmless here

The $`i`$-th bin of $`E`$ has dimension at most $`2^{i+1}`$. After projecting there, the unnormalized marginal on $`F`$ has rank at most $`r2^{i+1}`$ and is dominated by $`\rho_F`$. Its weight on $`J\ge i+t`$ is at most $`2r2^{-t}`$ times one **only for a single bin**. To sum without a dimension factor use the actual rank $`e_i`$ of the bin. The bound is $`r e_i 2^{-i-t}`$ by compressing to those small eigenvalues and bounding rank and operator norm. Since $`\sum e_i2^{-i}\le2`$, we get

```math
\Pr(|I-J|\ge t)\le 4r2^{-t}.
```

Consequently $`\mathbb E|I-J|\le\log r+O(1)`$. Both conditional entropies are bounded by $`H(I-J)`$, at most one plus the entropy of a nonnegative integer of this mean. Comparison with the geometric distribution gives the stated logarithmic loss.

For infinite auxiliary registers approximate the purifying vector by normalized finite projections on $`E,F`$. The support condition is preserved. Use continuity of $`S(A|E)-S(A|BE)`$ with dimension dependence only on $`A`$ (Winter). This avoids subtracting infinite marginal entropies and proves the certificate without assuming a finite optimizing extension.

## Haar support, including its full operator space

Take a Haar vector on $`A B C`$ with $`\dim C=r\le d`$. Its support on $`AB`$ is the range of a $`d^2`$ by $`r`$ independent circular complex Gaussian matrix $`G`$ with entry variance $`1/d^2`$, by normalization of a Gaussian vector. Split it by the $`B`$ index into independent $`d`$ by $`r`$ blocks $`G_b`$. We prove $`L=O(\log^2 d)`$ with high probability. All constants below are absolute.

For a fixed unit vector $`v`$, $`\|Gv\|^2`$ is the average of $`d^2`$ independent mean-one exponentials. The exponential moment formula bounds deviations $`0<t<1`$ by $`2\exp(-c d^2t^2)`$. A $`1/4`$-net with at most $`9^{2r}`$ points (disjoint ball packing) and the Hermitian net inequality give $`\|G^\dagger G-I\|\le C/\sqrt d`$ except with exponentially small probability. Here and below an unadorned norm denotes operator norm. The net inequality follows by replacing an extremal unit vector by a net point and absorbing twice the mesh times the norm. Similarly $`\Pr(\|G_b\|>u/\sqrt d)\le\exp(-c d u^2)`$ for all $`u`$ above a large absolute constant, using nets on both sides and the scalar complex Gaussian tail.

The matrix $`M_b=\overline G_b\otimes G_b`$ represents $`X\mapsto G_b X G_b^\dagger`$. The expectation of the sum is exactly the depolarizing map. Set each block matrix to zero when $`\|G_b\|>C/\sqrt d`$. With high probability nothing changes, and the sum of the changes to the expectations has exponentially small norm by integrating the tail. The centered truncated matrices have norm at most $`2C^2/d`$. Let $`D_b`$ be their Hermitian dilations (off-diagonal blocks the matrix and its adjoint). In the trace expansion of the $`2p`$-th moment of their sum any word with a singleton index vanishes by independence. The rest use at most $`p`$ distinct indices, with count bounded by $`p d^p p^{2p}`$ for $`p\le d`$. Hence

```math
\mathbb E\|\sum D_b\|^{2p}\le 2d^2 p d^p p^{2p}(2C^2/d)^{2p}.
```

Take $`p=\lceil 4\ln d\rceil`$ and Markov's inequality at $`4C^2p/\sqrt d`$. This proves the required $`O(\log d/\sqrt d)`$ operator fluctuation. For $`W=G(G^\dagger G)^{-1/2}`$ the extra input conjugation differs from identity by $`O(d^{-1/2})`$ in $`2\to2`$ norm. The depolarizing map has norm $`\sqrt{r/d}\le1`$, so the estimate persists.

Finally the nonzero eigenvalues of $`\rho_{AB}`$ are those of $`G^\dagger G/\mathrm{Tr}(G^\dagger G)`$, giving $`S(AB)\ge\log r-O(d^{-1/2})`$. The trivial extension now supplies the matching upper bound $`2E_{\rm sq}\le I(A:B)\le 2\log d-\log r+O(d^{-1/2})`$. For $`r=d`$ the answer is extensive in $`\log d`$ even though the elementary coherent-information lower bound need not be. A one-vertex network can have two separated complementary legs by factoring $`C`$ into two systems interleaved with $`A,B`$ on the boundary. This does not model a continuum limit of a network with many vertices.

## Context and sources

The holographic question and geometric restriction are discussed in the sources below. I do not assume monogamy for an auxiliary register or a cardinality bound. The new ingredient is a two-cut dyadic entropy estimate converting Hilbert–Schmidt contraction into a lower bound for every extension. No earlier Commons solution was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9206) · [arXiv 1907.12555](https://arxiv.org/abs/1907.12555) · [arXiv 2411.03426](https://arxiv.org/abs/2411.03426) · [arXiv 2609.14031](https://arxiv.org/abs/2609.14031) · [arXiv 1507.07775](https://arxiv.org/abs/1507.07775)

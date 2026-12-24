# Five suffice, and six do not

Identify bipartite vectors with complex $`d` by $`d` matrices, isometrically for the Frobenius norm. Schmidt rank is matrix rank. Write $`N=d^2`, $`r=d(d-1)/2`, and $`p=N-r-1`. I prove the largest-eigenvalue test with the sum of the $`p` smallest eigenvalues. This sharpens the subspace step (Lemma 5) in the argument of An and Lee. The important change is to count **unordered** eigenlines.

## A sharp normal-matrix lemma

Every complex subspace $`V\subset M_d(\mathbb C)` of dimension at least $`r+1` contains a nonzero normal matrix. The strictly upper triangular space shows optimality.

Consider the smooth manifold

```math
X=\big((U(d)/U(1)^d)\times\mathbb{CP}^{d-1}\big)/S_d.
```

The first factor consists of ordered orthogonal rank-one projections $`P_1,\ldots,P_d` summing to the identity. Permute them and the homogeneous coordinates of the second factor together. The action is free on the first factor, even when some coordinates on the second agree. Hence $`X` is compact without boundary and has real dimension $`d^2-d+2(d-1)=2p`. There is a smooth map

```math
f:X\longrightarrow \mathbb P(M_d(\mathbb C)),\qquad
(P,[z])\longmapsto [\sum_i z_i P_i].
```

It covers the normal lines by the spectral theorem. We never need the image to be a manifold.

Take $`V_0` to be the strictly upper triangular space plus the complex span of $`D=\operatorname{diag}(1,2,\ldots,d)`. An upper triangular normal matrix is diagonal (compare the norms of its first row and column and induct). Thus the inverse image of $`\mathbb P(V_0)` consists of exactly **one** point. Indeed $`D` has simple spectrum and simultaneous permutations were quotiented out.

The intersection is transverse. Modulo $`V_0` the target tangent coordinates at $`[D]` are the strictly lower entries and the diagonal modulo $`\mathbb C D`. Varying $`[z]` accounts for the latter. Varying the orthogonal flag by a skew-Hermitian $`K` contributes $`[K,D]`, whose lower entry $`ij` equals $`(j-i)K_{ij}`. The strictly lower entries of $`K` are freely specifiable complex numbers. This is a real-linear isomorphism onto the remaining coordinates.

All projective $`r`-planes have real codimension $`2p` and are smoothly isotopic in the ambient projective space. The mod-two intersection number with $`f` is therefore always one. Explicitly, if some such plane missed the image, carry the first plane to it by a smooth path of ambient unitaries (on the $`N`-dimensional vector space). Apply their inverses to $`f` to get a homotopy, stationary near its ends. By relative transversality one can perturb it in the interior to be transverse to the first plane, fixing both ends. Its inverse image would be a compact one-manifold with a single boundary point, impossible. Equivalently the perturbation follows from Sard's theorem by composing at interior times with small unitary rotations having a smooth bump factor in time, since the unitary action is transitive and the ends are already transverse. This proves the claim by taking an $`(r+1)`-dimensional subspace of $`V`. Repeated eigenvalues cause no exception.

## From the lemma to absolute Schmidt number

Take any Hermitian witness $`W` nonnegative on singular matrices, in the sense $`\langle B,WB\rangle\ge0` whenever $`\det B=0`. A negative eigenspace has dimension at most one, since a complex two-plane always contains a nonzero singular matrix by the homogeneous determinant polynomial. If a negative eigenvalue exists, normalize it to $`-1` and call the corresponding Frobenius-unit eigenmatrix $`A`. It is invertible.

Suppose the restriction to $`A^\perp` has $`r+1` eigenvalues strictly below one. Let $`E` be the span of those eigenvectors. Apply the lemma to $`A^{-1}E` to find a normal $`Z` with $`B=AZ\in E` and $`\|B\|_F=1`. An eigenvalue $`\zeta` of largest modulus satisfies

```math
1=\|AZ\|_F\le\|A\|_F\|Z\|_{\rm op}=|\zeta|.
```

But $`B-\zeta A=A(Z-\zeta I)` is singular. Its witness expectation is $`\langle B,WB\rangle-|\zeta|^2<0` since the mixed term vanishes. This contradiction shows that at least $`p` eigenvalues are at least one.

Consequently for every state $`\rho` with eigenvalues $`\lambda_1\ge\cdots\ge\lambda_N` and every joint unitary $`U`,

```math
\operatorname{Tr}(W U\rho U^\dagger)
\ \ge\ -\lambda_1+\sum_{i=N-p+1}^N\lambda_i
```

for the normalized indefinite witnesses. Indeed the negative line receives at most the largest eigenvalue and the high spectral subspace receives at least the sum of the smallest $`p`. Positive witnesses already give nonnegative expectation. The convex hull of projectors on unit singular matrices is compact, and separation from it would give such a witness (subtract the separating constant times identity). Thus a nonnegative right side implies a probabilistic decomposition into vectors of rank at most $`d-1`. At $`d=3` the sum begins at index five.

## Sharpness

Take the normalized projector onto $`V_0`. Its $`r+1` nonzero eigenvalues coincide, so the test with $`p+1` smallest eigenvalues holds with equality. Every vector in any pure-state ensemble must lie in the support, by positivity on its orthogonal complement. Within $`V_0` the singular matrices are exactly the strictly upper triangular ones, by taking the determinant. Their span misses $`D`. Such an ensemble cannot reproduce the projector. Thus the count is optimal in every $`d\ge2`.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

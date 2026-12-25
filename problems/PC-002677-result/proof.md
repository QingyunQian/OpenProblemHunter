# Localization-resolved counting on finite open lattices and a separable example

Partial finite-volume method, with a shape-dependent hierarchy computed for separable chain sums only. The general reconstruction of subextensive spectra from bulk symbols and terminations remains open.

The marked potential uses already computed finite eigenvalues and root spaces, so its Laplacian returns the counts by construction. It organizes integer multiplicities even with Jordan blocks. The separable example gives an independent hierarchy with surface-order states compressed to smaller skeletons. A singular-gap test below supplies a finite-precision margin for the concentration counts at a supplied spectral point.

## Construction

Use the actual finite polytope including its termination. Let $`P`$ project onto sites within depth $`R`$ of a chosen union of faces (all orbitals), and $`W=I-P`$. The range of choices includes intersections of tubes, unions of low-dimensional faces, and individual named faces. Euclidean distance in lattice units suffices. Fix $`0<\eta<1`$. Find distinct zeros $`\lambda`$ of the ordinary determinant and put $`B=H-\lambda I`$. For any $`k\ge1`$ compute the polynomial

```math
D_{k,W}(\tau,z)=\det[(B^k)^*B^k+\tau(W-zI)].
```

Take the lowest power of $`\tau`$ with coefficient not identically zero in $`z`$. Its exponent is $`m=\dim K`$ for $`K=\ker B^k`$. Dividing the coefficient by its value for the identity perturbation gives

```math
\det(V^*WV-zI_m),
```

where $`V`$ is any orthonormal frame of $`K`$. In the splitting $`K\oplus K^\perp`$ the unperturbed lower block is positive definite. To order $`m`$ every column on $`K`$ supplies one perturbation and all complementary columns must be unperturbed. This proves both statements including the normalization.

Count the roots in $`[0,\eta]`$ with multiplicity. By min-max this integer $`c_P(\lambda)`$ is the largest dimension of a subspace of $`K`$ on which every unit vector has at least $`1-\eta`$ of its mass on the probe. Use $`k=1`$ for eigenvectors and $`k`$ equal to the matrix size for algebraic root spaces. Their unfiltered counts give geometric and algebraic multiplicity respectively. The latter includes generalized vectors and is not a count of independent eigenvectors. The same method on $`H^*`$ tests left localization at the conjugate pole.

Take $`P_r`$ on the $`r`$-skeleton tube, $`P_{-1}=0`$, $`P_d=I`$. The differences $`c_{P_r}-c_{P_{r-1}}`$ are nonnegative by order and sum exactly to $`m`$. Thus a simple state is assigned to its smallest passing skeleton. A state on two separated corners can pass their union without passing either alone. At a degeneracy the differences are counts of additional available directions. Individual nonnested probes need not have commuting compressions, so one should retain their separate distributions without adding them. More generally replacing $`W`$ by $`\sum t_i W_i`$ for arbitrary real $`t_i`$ tests weighted spatial costs.

## Potentials and limits

Write $`c`$ for any of these nonnegative counts, optionally restricted to a spectral window or an isolated band. Use the marked product $`\prod_\lambda(E-\lambda)^{c(\lambda)}`$. Its log modulus divided by $`L^j`$ is $`\Phi_{c,j}`$, locally integrable even at exact zeros. Then

```math
\Delta\Phi_{c,j}/(2\pi)=L^{-j}\sum_\lambda c(\lambda)\delta_\lambda.
```

Integration against a cutoff isolating one level gives its exact scaled multiplicity. At $`j=0`$ an isolated corner multiplet produces its full integer charge. At common normalization the skeleton potentials telescope to the original one for algebraic counting. The power $`j`$ measures proliferation, independent of the skeleton index. Read total counts at finite size before choosing normalization, or normalize by the observed total and keep that total separately. This avoids swamping small bands by bulk terms. Families mixed even inside a single probe can be refined by additional probes or windows. Spectrally and spatially indistinguishable labels have only a combined observable multiplicity.

For uniformly bounded hopping and degree all poles lie in a fixed disk. With bounded scaled mass, weak convergence of the measures implies distributional convergence of potentials because the log kernel convolved with a smooth compact test function is continuous on the disk. The converse follows by the displayed Laplacian and compact support. Subsequences always exist under these bounds. Terminations alternating between two corner on-site energies already preclude a universal unqualified limit. The probes can be scanned in $`R,\eta`$. For example $`R=\lfloor\sqrt L\rfloor`$ separates uniform exponential transverse tails from delocalized coordinates with bounded $`O(1/L)`$ one-site marginals, at any fixed interior threshold.

## Exact hierarchy and hybridization

On $`1,\ldots,L`$ take unit nearest-neighbor hopping with diagonal $`h>2`$ only at site one. There is one eigenvalue above two (Rayleigh and rank-one interlacing), tending to $`h+1/h`$ by truncating the half-line vector $`h^{1-j}`$, with exponentially small residual and fixed gap. The other $`L-1`$ eigenvalues lie strictly in $`(-2,2)`$ by strict interlacing since every open-chain sine mode touches site one. Their normalized vectors are proportional to $`\sin((L+1-j)\theta)`$ and have maximum mass $`O(1/L)`$ uniformly. Indeed for $`\delta=\min(\theta,\pi-\theta)\le 2/L`$, use $`\sin x\asymp x`$ on $`[0,2]`$. Otherwise the sine-square sum is at least $`L/2-1/(2\sin\delta)\ge(1/2-\pi/8)L`$. Their empirical energies approach the law of $`2\cos U`$ for uniform $`U`$ on $`[0,\pi]`$ by interlacing.

Form the Kronecker sum of $`d`$ copies with generic fixed complex coefficients. Avoiding countably many proper hyperplanes ensures simple sums at every size, and the operator is finite range and can be non-Hermitian. For any subset $`I`$ of coordinates in the bound mode, there are exactly $`(L-1)^{d-|I|}`$ modes. The above probes assign them for large $`L`$ to skeleton $`d-|I|`$ by a union bound on the remaining coordinates. At this count power their limiting measure is the weighted sum **in law** of the bound energies and independent cosine variables with the chosen coefficients. In particular there is one all-bound corner atom.

Conjugate in coordinate one by the diagonal $`r^{j-1}`$ with $`0<r<1`$. This changes only finite hopping amplitudes. For an extended eigenvector $`v`$, the recurrence gives $`v_j/v_1=U_{j-1}(\cos\theta)-hU_{j-2}(\cos\theta)`$ with Chebyshev polynomials of the second kind and $`U_{-1}=0`$. Its absolute value is at most $`(1+h)j`$. Thus the normalized right tail after conjugation is at most $`(1+h)^2\sum_{j>R}j^2r^{2j-2}`$, uniformly. The bound mode stays at the same end. Every family with $`1\notin I`$ drops one skeleton dimension while keeping its entire spectral measure and count exponent. For instance a one-bound-coordinate family in three dimensions can move from a surface to a hinge. Even the full unmarked finite determinant is unchanged, proving why spatial information is essential.

## What information the potential needs

The construction above uses the finite eigenvalues and the corresponding root spaces as inputs, whether the latter are computed explicitly or through determinant coefficients. Once those marks are known, the Laplacian returns the multiplicities by construction. Only the separable example here gets the hierarchy independently from the one-dimensional terminations. The general bulk and shape reconstruction remains open.

One practical issue is whether a small perturbation of the root-space calculation changes a mark. For the supplied spectral value put $`T=(H-\lambda I)^k`$ with kernel dimension $`m`$ and smallest nonzero singular value $`s>0`$. Suppose the matrix used differs by at most $`e<s/2`$ in operator norm. Take the bottom $`m`$ right singular vectors of this perturbed matrix. The singular min-max principle puts those singular values at most $`e`$ and the rest at least $`s-e`$. For any unit vector $`x`$ in their span one has $`\|Tx\|\le2e`$, hence its distance to the original kernel is at most $`2e/s`$. The largest sine of the principal angles is thus at most $`2e/s`$.

Choose principal frames with paired phases. Their operator-norm difference is at most $`2\sqrt2 e/s`$, by $`2\sin(\theta/2)\le\sqrt2\sin\theta`$ on this angle range. Since $`\|W\|\le1`$, the two compressed Hermitian matrices differ by at most $`4\sqrt2 e/s`$. Thus a spectral gap to the threshold $`\eta`$ larger than this margin certifies the same count, separately for each skeleton. An error $`d`$ in $`H-\lambda I`$ contributes at most $`k d(\|H-\lambda I\|+d)^{k-1}`$ to $`e`$ by telescoping. The test concerns a prescribed approximate subspace dimension, without claiming stability of Jordan structure or resolving nearby eigenvalues.

## Context and sources

The shape and higher-order skin questions are motivated by 2407.01296 and 2405.03750. The additional datum here is a family of polynomial probes of root-space concentration, retaining counts at each energy before taking any large-volume limit. I found no earlier Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2677) · [arXiv 2407.01296](https://arxiv.org/abs/2407.01296) · [arXiv 2405.03750](https://arxiv.org/abs/2405.03750)

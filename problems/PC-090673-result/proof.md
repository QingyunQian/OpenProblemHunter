# An inverse cube-root upper bound on ballistic weight away from three interaction resonances

Milestone 1 in a strong-interaction limit, including the ray $`(V,W)=(3s/2,s)`$ as $`s\to\infty`$. The estimate is for the actual finite-coupling dynamics with the thermodynamic limit first.

For $`M=\min(|V|,|V-W|,|V-2W|)\ge1`$ the infinite-temperature Drude weight satisfies $`D_{\rm tr}\le C M^{-1/3}`$ with an absolute constant. No finite nonzero interaction is claimed to have exactly zero weight.

## A variational observation

Write $`H=D+T`$ for the diagonal density interactions and hopping, and $`\|A\|_*^2=2^{-L}\mathrm{Tr}(A^\dagger A)/L`$. For every extensive sum $`B`$ of translates of a fixed finite-range number-preserving Hermitian observable,

```math
D_{\rm tr}\le\limsup_{L\to\infty}\|J-i[H,B]\|_*^2 .
```

Indeed subtract a scalar to center the density, so $`\|B\|_*`$ is bounded by disjoint-support factorization. The time average of the derivative has norm at most $`2\|B\|_*/t`$. The squared norm of the averaged current is the triangular Cesàro average of the tracial correlation, giving the same limiting weight. Equivalently in the thermodynamic fluctuation Hilbert space this is projection onto frequency zero. Fixed-time thermodynamic correlations exist by finite-range propagation and product trace, with a summable spatial tail for each bounded time interval. The limiting correlation is continuous positive definite, so both time averages converge by spectral integration. The trial range will be fixed until after both limits.

## Correcting ordered labels

In an occupation word put a label on each bond with equal bits, colored $`+1`$ for 11 and $`-1`$ for 00. At a right hop $`10\to01`$ call the bond good if the two outside neighbors coincide. On a good hop exactly one label moves two bonds without crossing another label. Its displacement equals twice its color, as one checks on 1101 and 0100.

Fix $`k\ge1`$ and $`R=8k+8`$. At each bond position $`z`$ read the $`k`$ most recent labels looking left starting at $`z`$ within $`R`$ bonds, padding missing entries by zero. For colors $`s_0,\ldots,s_{k-1}`$ in this order set

```math
F_z=\sum_{j=0}^{k-1}(1-j/k)s_j,\qquad B_0=-\tfrac12\sum_z F_z .
```

An incoming color $`s`$ at the front changes the weighted sum by $`s`$ minus the mean of the preceding $`k`$ colors. Thus, whenever the windows affected by a good right hop have sufficient labels, the change of $`B_0`$ is

```math
\Delta B_0=1-s\bar s_k,
```

where $`\bar s_k`$ is the mean of the $`k`$ colors immediately before the moving label in spatial order. Indeed only the two crossed cuts change their ordered lists. For the opposite displacement the list update is reversed. It suffices that the $`R-4`$ bonds immediately preceding the leftmost of the three potentially altered bonds contain at least $`k`$ labels: for the two crossed cuts these predecessors then fit, and for other cuts the two positions of the moved label agree in rank whenever both are in range. At the **far end** of a window one must also rule out losing the moved label without its replacement. Accordingly impose the same count in the $`R-4`$ bonds following the rightmost altered bond. This ensures any such edge-of-window label is too old to contribute.

Under the product trace the indicators for equal bits on any proper interval of bonds are independent fair bits (start with one site bit and propagate). The exceptional probability is $`O(e^{-ck})`$ by a binomial tail. Conditioned on a given local moving label and hop pattern, the sequence going outwards before that label has independent geometric gaps: the number $`m`$ of unequal bonds until the next equal one has law $`2^{-m-1}`$. The color multiplier is $`(-1)^m`$, of mean $`1/3`$. If the local pattern fixes an initial finite piece one can condition on this piece and start the gap construction just beyond it. In particular $`\mathbb E\bar s_k^2=O(1/k)`$ by summing the geometric correlations, with any bounded number of prescribed initial colors harmless. This computation can be made on the infinite product word since only the successful windows are needed on long rings.

Write $`R_0=J-i[T,B_0]`$. On a right hop its matrix element is the hopping sign times $`i(1-\Delta B_0)`$ using the common fermionic sign and the negative hopping convention. The residual restricted to good edges has squared star norm $`O(1/k)`$: distinct edge flips are trace orthogonal, and even on exceptional patterns $`|\Delta B_0|\le C k^2`$ by locality. Reverse hops are conjugates.

## Returning to the unrestricted Hamiltonian

On a bad right hop at $`(0,1)`$ put $`a=n_2-n_{-1}=\pm1`$. The diagonal energy change is

```math
(V-W)a+W(n_3-n_{-2}).
```

It has magnitude at least $`M`$. On bad hops define $`X_{yx}=(R_0)_{yx}/(i(D_y-D_x))`$ and set other entries to zero. This Hermitian sum of edge flips $`X_e`$ has range $`O(k)`$ per term and $`\|X_e\|_{\rm op}\le Ck^2/M`$ since each is a weighted partial permutation. The derivative $`i[D,X]`$ cancels exactly the bad part of $`R_0`$. The trial $`B=B_0+X`$ leaves the good residual and $`-i[T,X]`$.

There are $`O(L k)`$ potentially nonzero terms $`[T_e,X_f]`$. Each has norm at most $`C k^2/M`$. For $`e\ne f`$ it flips the symmetric difference of the endpoint sets. Two different unordered edge pairs cannot produce the same difference on a ring longer than four, since their mod-two difference would be a nonempty cycle with at most four edges. Thus these terms group in mutually orthogonal classes of size at most two. The remaining $`L`$ diagonal terms are individually traceless, so disjoint supports have zero inner product, leaving $`O(L k)`$ possibly nonzero ordered inner products. This proves

```math
\|[T,X]\|_*^2\le C k^5/M^2.
```

Fermionic signs do not change the flip sets, and every local term is even. Combining and choosing $`k=\lceil M^{1/3}\rceil`$ gives the claim. The construction allows $`W`$ itself to be as large as $`V`$ in order of magnitude. Exchanging the strong-coupling and infinite-time limits was not required.

## Context and sources

[#5607](https://github.com/OpenRSI-Foundation/physics-commons/issues/5607) bounds a specified point and proves strict thermal loss. I use the ordered labels of constrained transport (compare arXiv:2205.07901) to construct an explicit current corrector, then control the error for the unrestricted chain. The conclusion concerns a different regime from the fixed point bound.

[Proposal #5279](https://github.com/OpenRSI-Foundation/physics-commons/issues/5279) · [arXiv 2205.07901](https://arxiv.org/abs/2205.07901) · [arXiv 1710.11621](https://arxiv.org/abs/1710.11621)

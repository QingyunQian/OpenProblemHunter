# A finite-frequency edge memory after dense sector breaking in a Temperley-Lieb chain

An isolated chain with free ends, any $`N>2`$, and an explicit perturbation family. The memory is a nondecaying oscillatory component after all stationary components are removed.

The normalized edge autocorrelation has at least $`((N-2)/(N-1))^2`$ of its original spectral weight at frequencies $`\pm2\epsilon`$ combined, with the infinite-volume limit taken first. The field breaks word sectors at every site. Additional bond terms can destroy the original projector form. There is no finite decay time for this component.

## Hamiltonian and probe

Let $`P_i`$ be the specified normalized equal-pair projectors and take

```math
K=\sum_{i=1}^{L-1}(P_i+\epsilon b_i |33\rangle\langle33|_{i,i+1}),\quad
G=\sum_{i=1}^L Y_i,\qquad H=K+\epsilon G,
```

where $`Y=-i|1\rangle\langle2|+i|2\rangle\langle1|`$. Use any fixed half-line sequence $`|b_i|\le1`$ restricted to length $`L`$. Group the perturbation on each site as $`Y_i+b_i |33\rangle\langle33|_{i,i+1}`$ with the boundary term omitted on the last site. Each bounded local term changes some original reduced words. For instance a frozen alternating string of 1 and 3 changes under a flip of 1 to 2, with a shifted pattern as needed. These matrix elements do not cancel in the sum. Meanwhile $`[G,K]=0`$ since simultaneous real rotations preserve the equal-pair vector and fix color 3.

Use $`Z=|1\rangle\langle1|-|2\rangle\langle2|`$ at the left endpoint and write $`X=|1\rangle\langle2|+|2\rangle\langle1|`$. Use normalized trace inner products, so $`\|Z_1\|_2^2=2/N`$. Subtract the projection onto the specified stationary span. In fact any projection onto zero-frequency vectors only changes the constant part of its correlation. The argument below works even for the entire stationary subspace.

## A conserved vector in the rotating frame

For a basis word repeatedly cancel adjacent equal letters. Equivalently multiply generators of the free product of $`N`$ copies of the group of order two. The diagonal operator $`Q_L`$ reads $`Z`$ on the first surviving letter, returning zero on the empty word. It commutes with $`K`$: replacing an equal pair by any other equal pair leaves the reduced word unchanged. Thus the observable has the required overlap with unperturbed conserved quantities.

In the infinite-temperature product trace the reduced word walks on the regular degree-$`N`$ tree. After its first outward step the probability of ever returning to the root is $`1/(N-1)`$, by solving the biased nearest-neighbor hitting recurrence (outward probability $`(N-1)/N`$). After a return the eventual first letter is uniform independently of the first step. Without a return it is the original one. In fact

```math
\langle Z_1,Q_L\rangle=(2/N)P(\text{no return through step }L),\qquad
\|Q_L\|_2^2=(2/N)P(\text{nonempty at }L).
```

The first letter stabilizes almost surely by transience. In the half-line tracial Hilbert space $`Q_L`$ therefore converges in norm to $`Q`$ of squared norm $`2/N`$ and overlap $`(2/N)(N-2)/(N-1)`$.

For clarity this supplies a conserved vector in the infinite system too. The finite-volume evolutions converge for each fixed time on local observables by locality of bounded finite-range interactions. By isometry, approximate $`Q`$ first by a fixed $`Q_m`$, then compare to $`Q_L`$ under the finite evolution, which fixes $`Q_L`$. Taking $`L`$ and then $`m`$ to infinity proves invariance. No finite-size long-time average has been exchanged with a thermodynamic limit.

## Rotation and projection

The infinite-volume $`K`$ autocorrelation of $`Z_1`$ therefore has a zero-frequency atom of weight at least $`|\langle Z_1,Q\rangle|^2/\|Q\|^2`$, by the orthogonal projection onto invariant vectors. In the full dynamics the onsite rotation commutes with the $`K`$ evolution. It rotates $`Z_1`$ into $`Z_1\cos(2\epsilon t)`$ plus a signed $`X_1\sin(2\epsilon t)`$. The cross correlation of the latter with $`Z_1`$ is zero by flipping the sign of color 2 everywhere, a symmetry of $`K`$. Hence

```math
C_H(t)=\cos(2\epsilon t)\, C_K(t).
```

This shifts half the positive spectral measure to each of the two frequencies, with no possible destructive cancellation of atoms. Subtracting stationary projections removes spectral weight only at zero. The same conclusion holds for finite-volume subtractions followed by any thermodynamic subsequence, since the subtracted numbers are time independent. In units of the original probe norm squared the asserted lower bound follows. The Fourier averages against the two frequency characters isolate these surviving components by bounded convergence. The time scale $`\pi/|\epsilon|`$ is a recurrence period of this part, not a thermalization time.

## Context and sources

The reduced-word walk and edge memory are related to the pair-flip Mazur results in 2308.00738 and commutant analysis in 2108.10324. See also 2604.06461 on fragmentation. The extra point here is a controlled nonzero spectral line surviving subtraction of conserved charges, for dense perturbations of the specified projector chain. I found no earlier solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4276) · [arXiv 2308.00738](https://arxiv.org/abs/2308.00738) · [arXiv 2108.10324](https://arxiv.org/abs/2108.10324) · [arXiv 2604.06461](https://arxiv.org/abs/2604.06461)

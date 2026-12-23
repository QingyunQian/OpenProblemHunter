# Complete phase separation at J/t at least 6.05 via a depleted-lattice certificate

Milestone 1. Improve the large-exchange sufficient condition on the square lattice. Small exchange and the proposed threshold near 3.44 remain open.

Using the variational energy bound in Eq. (25) of arXiv:2611.03241, I prove $`\delta_{\rm ps}=1`$ for $`J/t\ge6.05`$. Without that external numerical bound the included integer certificates alone give $`J/t\ge7.45`$. Both bounds give an order-length perimeter estimate along tori of side divisible by four.

## Protect the interior bonds of a tile

Use periodic $`L`$ divisible by four, sufficiently large, $`N=L^2`$, and a binary occupation mask $`x`$ with $`n`$ electrons. Let $`K(x)`$ be the lowest energy of $`\sum x_i x_j\mathbf S_i\cdot\mathbf S_j`$ over unoriented nearest neighbours. Spins at holes are dummies. Put $`F_L=-K(1)/N`$ and let $`b`$ count mixed bonds. In the projected fermion model occupation blocks of exchange are ordinary spin Hamiltonians (site spin bilinears are even). There are $`2n-b/2`$ occupied bonds. Hopping on each edge is bounded below by $`-t`$ times its mixed projector, by its two-state exchange blocks, regardless of ordering signs. It therefore suffices to improve $`K(x)\ge-F_L n`$ by a multiple of $`b`$.

Tile by aligned $`2\times2`$ squares and let $`b_0`$ count only mixed edges inside tiles. To prove

```math
K(x)+F_L n\ge c b_0
```

minimize the difference over all masks, breaking ties by fewest mixed edges **between** tiles. For a cut along two opposite tile seams let $`x',x''`$ reflect each half onto the other. Spin reflection gives $`2K(x)\ge K(x')+K(x'')`$. Indeed identify the second half with a conjugate copy by reflection and time reversal. Crossing terms are $`-C\otimes\bar D`$ for the two masked components. For Schmidt coefficients $`s_i`$ and bases $`u_i,v_i`$ compare the state with the two states repeating either basis on both sides. Internal energies average exactly, and crossing energies satisfy the required inequality by $`2\Re(C_{ij}\bar D_{ij})\le |C_{ij}|^2+|D_{ij}|^2`$ weighted by $`s_i s_j`$. The variational principle finishes the comparison.

Both $`n`$ and $`b_0`$ average exactly, so both reflected masks minimize. The average external mismatch count decreases by the mismatches on the seams. Hence the selected minimizer has none, as each external edge can be cut. Its tiles are consequently determined by one tile replicated by successive reflections. The same argument works for $`2\times1`$ tiles.

## The four nonconstant patterns

For the infinite-volume limit take the bound $`F_L\ge f=0.66804`$ for sufficiently large $`L`$, using the thermodynamic $`-0.668047`$ ceiling from the cited Eq. (25) and the vanishing boundary correction. The extra margin matters. For a repeated tile let $`k`$ be its electron count.

* One occupied site gives disjoint four-spin squares, energy per occupied site $`-1/2`$. Two diagonal sites give the same components. Indeed each chosen corner is repeated around its touching tile vertex. The four-cycle Hamiltonian is the dot product of the two diagonal total spins, hence has minimum $`-2`$. Internal mixed edges per tile number $`2k`$.
* Two adjacent occupied sites give disjoint two-leg ladders, with two internal mixed edges per tile. Their energy per occupied site is at least $`-0.5862`$ by the certificate below.
* Three occupied sites give two internal mixed edges per tile. Their energy per occupied site is at least $`-0.6143`$, also certified below.

The constant masks need no correction. Thus one may take

```math
c=\min\{(f-1/2)/2,\ f-0.5862,\ 3(f-0.6143)/2\}=0.08061 .
```

Averaging over the four offsets counts each mixed edge with weight one half. Consequently, on the fixed-number space,

```math
H\ge-J(F_L+1/2)n+[J(1/8+c/2)-t]\,\widehat b .
```

The coefficient is strictly positive already at $`J/t=121/20`$. No assumption about commutation with hopping is needed.

## Local lower certificates

All energies below are for vector exchange without the scalar shift. For the ladder sum over translates of a seven-rung segment. Give both legs weights $`(3,8,12,12,8,3)`$ and the rungs $`(1,6,10,12,10,6,1)`$. Each edge is covered with weight 46. The local energy is at least $`-2\cdot46\cdot0.5862`$.

For three occupied corners group the reflected lattice around tile vertices into disjoint $`2\times2`$ squares. In each period of four such squares one is empty, its diagonal opposite is a center, and two are arms. Every center touches four arms, each arm touches two opposite centers, and no arms touch one another by edges. For each center take that square and all four neighboring arm squares. Include the four center edges and eight center-to-arm bonds at unit weight. On each arm include the edge parallel and nearest to the center face with weight 0.94, its opposite with weight 0.06 and the two transverse edges with weight 0.5. Both center contributions to the same arm sum to one on each edge. There are twelve occupied sites per center in the lattice. The certificate gives local energy at least $`-12\cdot0.6143`$.

For clarity, even though these are quantum operators sharing spins, a sum of scalar lower bounds is valid. For each finite cluster the minimum occurs in the total $`S^z=0`$ sector since the even number of spins permits only integer total spins and the Hamiltonian is rotation invariant. Flip the sign of the up basis vector on one sublattice. The negative Hamiltonian then has nonnegative off-diagonals. For any strictly positive vector $`v`$ and real symmetric such matrix $`A`$, $`Av\le u v`$ implies $`\lambda_{\max}(A)\le u`$, by diagonal similarity and row disks. Integer iteration is used only to find $`v`$.

The ladder routine encodes spins relative to a checkerboard, using $`A=(\sum w)I-4H_w`$ after the sign change, where $`H_w`$ uses the integer weights above. The arm routine uses physical bits and weights multiplied by 100, with sum 2000. Its matrix is $`200(5I-H)`$ for the physical cluster $`H`$, so every antiparallel bond contributes its integer weight to both diagonal and exchange. The trial vector is constant on square dihedral and global spin-inversion orbits. Every row inequality is checked on a representative since these permutations preserve the matrix. The two certificates need only 3432 and 11822 rows respectively.

## Independent fallback and thermodynamic conclusion

A tiled product of four-by-four trial states gives $`F_L\ge0.624`$ directly. The code uses the same checkerboard basis with all bond weights ten and a boundary staggered field during iteration only. With the field removed, internal exchange uses the exact Rayleigh quotient. Boundary expectations factor, transverse means vanish in the zero-magnetization sector and each crossing contributes minus the product of relative spin means divided by four (relative spins encoded as signs). This is the integer comparison in the first test.

Now tile by $`2\times1`$ rectangles. The only mixed pattern gives the same ladder and has one electron and one internal mixed edge. Averaging over the two directions and both offsets yields an improvement $`(0.624-0.5862)b/4`$ over the uncorrected spin bound. Including $`Jb/8`$ gives a strictly positive coefficient at $`J/t=149/20`$, independently of the full-plane preprint.

For either threshold the chord lower bound matches a filled strip with a partial last row and empty complement up to $`O(JL)`$. For example restrict a translation-averaged full spin ground state to the filled set, losing only the perimeter correction in the bond count. Hopping has zero expectation. This proves the stated perimeter estimate and equality with the endpoint chord in the thermodynamic limit, using the existence of the limit as in the proposal.

## Context and sources

[My earlier #5559](https://github.com/OpenRSI-Foundation/physics-commons/issues/5559) gave 8 by reflecting to constant occupations. Here I preserve mixed bonds inside tiles, evaluate all nonconstant reflected masks, and certify the hard three-site mask by a weighted 20-spin cluster. I use the full-plane energy ceiling in the cited bootstrap paper only for the stronger threshold.

[Proposal #5318](https://github.com/OpenRSI-Foundation/physics-commons/issues/5318) · [arXiv 2611.03241](https://arxiv.org/abs/2611.03241) · [arXiv cond-mat/9611195](https://arxiv.org/abs/cond-mat/9611195)

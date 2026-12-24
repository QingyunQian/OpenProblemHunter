# Exact frame cancellation for x-confined ancillary factors decorating 3D toric codes

Decoupled copies of the cubic three-dimensional Z_p toric code tensored with stabilizer factors each confined to at most w consecutive x coordinates, up to on-cell Clifford changes of basis. The A to C separation is along x.

The frame conditional mutual information is h log p for h cubic toric codes, including arbitrary independent ancillary factors of bounded x width. The gauge value is known. The added result is the exact cancellation of the aligned ancillary factors.

## Generator certificate

Use a large periodic cubic lattice with prime-dimensional qudits. Each cell owns its three outgoing positive edges in each of $`h`$ copies. Require that a repeating on-cell Clifford change of basis decomposes the generators into

* the incidence stars of each copy (oriented X exponents) and oriented plaquette Z cycles, and
* independent groups of ancillary qudits, each confined to a slab of at most $`w`$ consecutive x coordinates, with arbitrary stabilizer states there.

This includes identical repeated yz graph-state sheets of any finite interaction range within the sheet. The slab factors can have subsystem symmetries. Require product sector choices on independent logical factors, for example unique ancillary graph states and fixed trivial Z holonomies for the gauge copies. A supplied change of generators can be checked by Pauli multiplication in both directions and the slab condition by block membership. A uniform on-cell symplectic transformation can even be searched over a finite group. These are sufficient certificates. Entropies of unions of cells are unchanged under the on-cell unitary.

## Geometry

Use cells in $`[0,3L)^2\times[0,L)`$ with integer coordinates. Remove the middle square column $`[L,2L)^2\times[0,L)`$. Call the left and right blocks of the middle y row A and C. The two full bars at $`y<L`$ and $`y\ge2L`$ form B. Take $`L>w+1`$ and all torus periods greater than $`6L+4`$. Compute

```math
S(AB)+S(BC)-S(ABC)-S(B).
```

Each ancillary slab misses at least one of A and C. Its four entropies therefore cancel in pairs, independently of any rank deficiencies of its boundary operators. This step uses no area-law expansion.

## Gauge calculation

One gauge state in the Z basis is the uniform superposition of gradients of vertex labels over the finite field. Vanishing plaquette circulations and holonomies give precisely gradients by path integration, and stars act transitively. For any edge set $`R`$ let $`c_R`$ count connected components of its spanning graph including isolates. For $`V`$ vertices the gradient space has dimension $`V-1`$. Its subspaces supported entirely in $`R`$ and in the complement have dimensions $`c_{\bar R}-1`$ and $`c_R-1`$ by constancy on the other graph's components. Quotienting by the two subspaces gives equiprobable orthogonal Schmidt blocks (each coset is a Cartesian product). Hence

```math
S(R)/\log p=V+1-c_R-c_{\bar R}.
```

Equivalently this is the number of vertices incident to both colors plus one minus the two nonisolated component counts.

For each union in the expression, the selected nonisolated graph has one component except B, which has two. Indeed face neighbors connect and the two B bars have disjoint one-step extensions. The complementary nonisolated graph always has one. Each exterior cell connects vertically to the space above or below the frame because selection is an extrusion, and these spaces join around the outside. Every additional complementary endpoint touches an exterior owner. Each vertex's mixed-color indicator depends only on the cell at the vertex and its three immediate negative neighbors. None meets both A and C, so every such term cancels separately. Only the selected component count survives, giving $`-1-1+1+2=1`$ per copy.

The surviving bit in base $`p`$ is the global redundancy of star labels per connected component, the same constraint that makes an isolated electric charge impossible in a closed system. It detects the number of independent bulk charge labels. In particular the calculation proves zero on the entire allowed ancillary class without presuming smooth boundaries or separating out fitted constants.

## Scope of the cancellation and a finite diagnostic

The $`h\log p`$ contribution is the connected-boundary correction of Grover, Turner and Vishwanath for discrete gauge theories. The elementary rank calculation above verifies its value with the stated cell ownership and global sector. The additional cancellation uses a tensor product over ancillary factors of bounded extent in the **separation direction**. The proof works for arbitrary states of each independent factor because a missing end of a conditional mutual information makes that factor's contribution identically zero.

More generally, in the displayed factorization let $`\mathcal B`$ be just the factors meeting both A and C. The excess above the gauge value is precisely the sum of those factors' conditional mutual informations, hence is nonnegative and bounded by

```math
2\log p\sum_{j\in\mathcal B}\min(n_{A,j},n_{C,j}),
```

where $`n_{R,j}`$ is the number of factor-$`j`$ qudits in region $`R`$. Indeed $`I(A:C|B)=S(A|B)-S(A|BC)`$ and each conditional entropy has magnitude at most $`\log\dim A`$ by subadditivity and Araki-Lieb, with an identical bound using C. A single Bell pair straddling A and C with no B component attains the one-pair upper bound. It illustrates why confinement only in a different coordinate cannot support this factorwise proof. It is not a construction of a translation-invariant gapped phase.

## Context and sources

In response to the [review of #6644](https://github.com/OpenRSI-Foundation/physics-commons/issues/6644), I credit Grover, Turner and Vishwanath (arXiv:1108.4038, Phys. Rev. B 84, 195120) for the discrete-gauge contribution and narrow the scope to x-confined factors. Han et al. (2604.27053) motivate a three-dimensional extension. Williamson, Dua and Cheng (1808.05221) warn that boundary cancellation alone can leave subsystem artifacts. Here the sector rank and a separate exact cancellation for arbitrary transverse sheets are proved directly.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11350) · [arXiv 2604.27053](https://arxiv.org/abs/2604.27053) · [arXiv 1808.05221](https://arxiv.org/abs/1808.05221) · [arXiv 1108.4038](https://arxiv.org/abs/1108.4038)

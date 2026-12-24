# A symmetric triangular blockade deformation with an exact three-sublattice revival tower

Deformation branch with an explicit weakness metric. The perturbation has arbitrarily small operator norm per site relative to PXP, is a sum of translates of one small finite-support operator, and preserves all lattice symmetries. Its range depends on the desired strength.

A local color test on a disk gives exact revivals from a short-range-entangled tripartite state arbitrarily close in local spatial average to the maximum-density pattern. The returning tower has logarithmic entanglement. A fraction tending to one of the initial spectral weight lies in a band where I prove a fixed local discrepancy from the microcanonical ensemble.

## A local operator with small norm density

Take periodic triangular tori with both periods divisible by three and growing. Let $`N`$ count sites and $`h_i`$ be the unit PXP flip. Write $`B`$ for a graph ball of fixed radius $`R`$ and $`m=1+3R(R+1)`$ for its size. For each color $`a`$, let $`P_a`$ test that $`B`$ contains at least two excitations, all of color $`a`$. Define on the blockade space

```math
T_a=\sum_{i\in B,\ c(i)\ne a}h_iP_a,\qquad
v_B=-m^{-1}\sum_a(T_a+T_a^\dagger),\qquad
H'=H+\sum_{\text{centers}}v_B.
```

Only one extra shell is read. Translations and point operations merely permute colors. The output records the unique added minority site, and at least two majority excitations identify the original color. Thus different sites and colors have orthogonal output spaces. The inputs for distinct colors are orthogonal, and the output is orthogonal to every input. Consequently $`\|\sum T_a\|\le\sqrt m`$ and $`\|v_B\|\le1/\sqrt m`$, including the adjoints. The energy perturbation norm is at most $`N/\sqrt m`$, while $`\|H\|\ge N/3`$ by the all-plus product on A with B and C empty (here and below B as a color is distinguished from the ball by context). The relative bound is $`3/\sqrt m`$. For any prescribed tolerance choose the range once, independently of the system size. Every allowed edge in configuration space loses only a fraction between zero and one of its flip amplitude.

## State and dynamics

Tile by rhombi of side $`p`$ lattice steps with $`p\ge6`$ divisible by three, using sizes divisible by $`p`$. Put a single fixed pair of nearby A sites in each tile in $`(|10\rangle-|01\rangle)/\sqrt2`$. All other A sites start excited, all other colors empty. Choose $`R\ge6p`$ so every ball contains at least two complete tiles, for instance the tile of its center and a neighbor, by the triangle inequality. This is a finite-depth state with one lost excitation per tile. The tiling belongs only to the preparation.

On every configuration in this support even allowing arbitrary free A bits, every ball passes the A test. An allowed non-A flip is subtracted by each of the $`m`$ balls containing its site with coefficient $`1/m`$. No adjoint acts because there is no minority. Every A flip remains. Thus the action is exactly $`\sum_{i\in A} X_i`$. The sum of the two flips on each singlet vanishes, so the asserted subspace is invariant under the full generator. The minority colors stay empty. For $`s=N/p^2`$, $`F=N/3-2s`$, the tripartite Fourier density with weights $`1,e^{2\pi i/3},e^{-2\pi i/3}`$ is

```math
[s+F\cos^2 t]/N.
```

Global return probability is $`\cos^{2F}t`$ with exact period $`\pi`$ for every torus. Color rotations give the other preparations.

## Tower and thermodynamic test

Keep the dark pairs fixed and take the symmetric Dicke vector of the $`F`$ free sites in the X basis with $`j`$ minuses. This is an exact eigenvector at $`F-2j`$ with return weight $`2^{-F}\binom Fj`$. A cut between tiles has Schmidt rank at most $`F+1`$. General cuts cost additionally one bit per crossed pair, an area term for regular regions.

In the full constrained infinite-temperature ensemble the occupation at any site is at least $`1/128`$. Indeed the probability that its six neighbors are all empty is at least $`2^{-6}`$ by deleting them (at most $`2^6`$ preimages), after which its occupation is a fair bit. Every off-diagonal single-flip matrix element of $`H'`$ is at most one in magnitude, hence the normalized trace of $`(H')^2`$ is at most $`N`$. The window $`|E|\le N^{2/3}`$ omits at most $`N^{-1/3}`$ of the Hilbert space. Its microcanonical site occupation therefore stays above $`1/128-o(1)`$, whereas every tower vector gives exactly zero on a chosen minority site. The binomial return measure has variance $`F`$ and assigns $`1-o(1)`$ to this same window. This verifies atypicality without assuming chaoticity of the complement or absence of degeneracies.

## Context and sources

I build on the deformation and type-II pinning ideas in the cited scar literature. The new construction uses the norm of an orthogonal sum of forbidden exits, translation averaging, and sparse dark pairs to avoid choosing a color in the Hamiltonian. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12073) · [arXiv 2003.02825](https://arxiv.org/abs/2003.02825) · [arXiv 2504.12383](https://arxiv.org/abs/2504.12383) · [arXiv 2605.05297](https://arxiv.org/abs/2605.05297) · [arXiv 2605.05296](https://arxiv.org/abs/2605.05296)

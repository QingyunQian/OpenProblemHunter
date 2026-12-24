# Shared density moments and a strict finite element mode conversion certificate

An SDP hierarchy for arbitrary nonnegative row-stochastic filters. A reproducible mass-lumped one-dimensional benchmark uses a fixed physical radius. Costs are given as matrix dimensions and dense arithmetic bounds.

On the two-interior-node mesh the independent-box SDP is at least $`1/17`$. The basic filtered relaxation certifies at most $`1/61`$, and its two-variable refinement certifies the exact attainable $`1/65`$. The objective is the fraction of modal intensity converted from even to odd.

## Relaxation

Write $`w=(1,z)`$ and lift $`M=ww^T`$, $`M_{00}=1`$, $`M\succeq0`$. Keep the independent-box SDP inequalities

```math
[ (b_i w_0-C_i z)^2 ]_M\le d_i^2 M_{ii},
```

where the brackets replace products by matrix entries. Add symmetric $`-M\preceq Y_j\preceq M`$ and the row equations

```math
b_i M_{0,:}-C_i M_{1:n,:}=d_i\sum_j H_{ij}(Y_j)_{i,:}.
```

Indeed $`Y_j=\theta_j M`$ works for every physical design. The same unknown matrix is used at all receiving nodes. For selected small blocks $`J`$ add $`M_s\succeq0`$ for each sign vertex $`s`$ on $`J`$ with $`\sum_s M_s=M`$, $`\sum_s s_jM_s=Y_j`$ for $`j\in J`$. Multilinear interpolation with weights $`\prod_{j\in J}(1+s_j\theta_j)/2`$ proves validity. Separate blocks can use separate decompositions.

Maximize the lifted objective. For a ratio with positive physical denominator scale **all** matrices by its reciprocal, set the lifted denominator to one and allow scaled $`M_{00}\ge0`$. This closed relaxation includes every physical point, and projects into the correspondingly normalized independent-box relaxation. Thus the upper bound can only improve, including in extended values. Other valid common constraints can be kept on both sides.

## Benchmark, including analytic SDP certificates

Use continuous linear elements on $`(0,3)`$ with Dirichlet ends, mesh size $`\ell=3/(n+1)`$, unit diffusion, reaction $`1+\widetilde\theta`$, and constant source two. Lump the mass and divide by $`\ell`$. Thus $`C`$ has diagonal $`1+2/\ell^2`$ and neighbors $`-1/\ell^2`$, $`d_i=1`$ and $`b_i=2`$. Use convolution on design nodes with kernel $`(1-|x|/1.5)_+`$, renormalized at edges, for **all** meshes. Project the driven field on the first two discrete sine modes and maximize the second intensity divided by their summed intensity. The first projection is positive by the discrete maximum principle. At $`n=2`$ these modes are exactly the normalized even input and odd output, $`\ell=1`$ and the filter rows are $`(3,1)/4,(1,3)/4`$.

Put $`s=(z_1+z_2)/2,t=(z_1-z_2)/2`$, $`u=(\theta_1+\theta_2)/2,v=(\theta_1-\theta_2)/4`$. The equations become

```math
(2+u)s+vt=2,\qquad (4+u)t+vs=0.
```

The unfiltered choice $`(1,-1)`$ replaces $`v`$ by one at $`u=0`$ and attains $`1/17`$ by $`t/s=-1/4`$. It therefore lower bounds the optimal value of the unfiltered maximization SDP.

For the basic filtered SDP write $`S=[s^2]_M,T=[t^2]_M`$ in scaled units. Test the odd row with $`t`$. For each $`Y`$ between $`\pm M`$ one has $`|x^TYy|\le\sqrt{x^TMx\,y^TMy}`$ by contraction on the support. Thus

```math
4T\le \tfrac12\sqrt{T}\left(\sqrt{[(t+s/2)^2]_M}+\sqrt{[(t-s/2)^2]_M}\right)\le\sqrt{T(T+S/4)}.
```

This gives $`T/(S+T)\le1/61`$ with $`S+T=1`$.

For the pair refinement, on each vertex the form

```math
\tfrac12 t((4+u)t+vs)-t^2+s^2/64
```

is PSD. At opposite signs it is $`(t\pm s/8)^2`$ and at equal signs it is $`(1+u/2)t^2+s^2/64`$. Apply each to its own vertex matrix and sum. The tested odd row cancels the first term, giving $`T\le S/64`$. Opposite raw signs attain equality, with $`t/s=-1/8`$ and $`s=64/63`$. This certifies the exact filtered optimum.

## Mesh cost

The independent field lift has order $`n`$, $`O(n^2)`$ scalar variables and $`O(n)`$ row tests. The basic addition has $`n`$ symmetric matrices of order $`n+1`$, $`2n`$ new PSD blocks, and $`n(n+1)`$ equations. A fixed radius gives $`\Theta(n)`$ neighbors per interior node, hence $`O(n^3)`$ filter coefficients in the constraints counting repeated uses. Using $`O(n)`$ fixed-width blocks of at most $`b`$ variables multiplies the storage order by at most $`O(2^b)`$, whereas full vertex enumeration costs $`2^n`$. For fixed $`b`$ dense eigenvalue projections per sweep rise from $`O(n^3)`$ to $`O(n^4)`$. A naive dense normal-equation solve in scalar variables rises from $`O(n^6)`$ to $`O(n^9)`$ per factorization. These are implementation bounds, independent of iteration count. The basic version and adjacent pairs need no exponential growth under refinement.

## Context and sources

I use the physical-design quadratic relaxation setting of 2410.20375 and 2208.04411, with related photonic bounds in 2504.10469. The extra constraints share a matrix-valued first design moment across every filtered equation. I found no previous solution on the card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5525) · [arXiv 2410.20375](https://arxiv.org/abs/2410.20375) · [arXiv 2208.04411](https://arxiv.org/abs/2208.04411) · [arXiv 2504.10469](https://arxiv.org/abs/2504.10469)

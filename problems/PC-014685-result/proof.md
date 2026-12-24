# Cubic site modes are the unique simultaneous minimizers and the interaction tensor recovers their graph

Both parts for the periodic simple cubic spinless density interaction with nonzero uniform strength. The proof includes an explicit two-particle reconstruction and a rotated-mode entropy diagnostic.

The one-body commutant on the exterior square is exactly the site diagonal algebra. Hence all minimizing modes are its common eigenlines. Their pair energies recover adjacency, and a single two-mode rotation gives curvature 1 times the squared difference of two incident pair energies.

## Momentum input and the objective

Let $`G=(\mathbb Z/L)^3`$, $`L\ge3`$, $`N=L^3`$, and set $`a_x=N^{-1/2}\sum_k e^{ik\cdot x}c_k`$ with momenta in the dual lattice. The hopping dispersion is $`-2t_h\sum_\alpha\cos k_\alpha`$. Write $`V=g\sum_{x,\alpha}n_x n_{x+e_\alpha}`$, $`g\ne0`$. Equivalently in momentum input one may use

```math
V=\frac1{2N}\sum_{k,k',q}2g\left(\sum_{\alpha=1}^3\cos q_\alpha\right)
 c^\dagger_{k+q}c^\dagger_{k'-q}c_{k'}c_k .
```

Indeed the two orientations of a bond give the two Fourier phases and distinct-site products are already density pairs with the indicated normal ordering. Given any quartic convention, first take its matrix elements between normalized wedges using the anticommutation relations. Call the resulting Hermitian two-particle matrix $`W`$. All reconstruction below uses only $`W`$, so redundant symmetric pieces of the tensor cannot affect it.

In the interaction picture the generator at zero is $`W`$. For any tested mode basis let $`I`$ denote a two-element set of occupied modes and $`b_l(I)`$ its occupation indicator. Total number is conserved, so the local reduction is diagonal. The probability of switching the initial occupation of mode $`l`$ is

```math
p_l^{\rm flip}(t)=t^2\sum_{J:b_l(J)\ne b_l(I)}|W_{JI}|^2+O(t^3).
```

This follows from the first derivative of the state, including for time-dependent interaction-picture interactions. The linear entropy is $`2p_l^{\rm flip}(1-p_l^{\rm flip})`$, so its curvature is four times the sum. The distinction between initial occupation zero and one is already accounted for by using the flip probability.

In the site basis $`W`$ is diagonal with entries $`w_{xy}=g\mathbf1_{x\sim y}`$. All tests therefore attain zero, the absolute minimum. Conversely every off-diagonal transition changes some occupation. A common minimizing basis must diagonalize $`W`$ in the induced wedge basis.

## Uniqueness and a coordinate-free algorithm

Compute the following linear space by solving homogeneous equations in a one-particle matrix $`X`$,

```math
\mathcal C=\{X:[W,d\Gamma_2(X)]=0\},\quad d\Gamma_2(X)(u\wedge v)=Xu\wedge v+u\wedge Xv .
```

In the unknown site basis a diagonal $`X`$ works. For distinct $`x,y`$ take the matrix element from $`y\wedge z`$ to $`x\wedge z`$ with $`z`$ different from both. It is

```math
(w_{xz}-w_{yz})X_{xy}.
```

There always exists a distinguishing third site. If $`x,y`$ differ in one or two coordinates, step from $`x`$ in a coordinate where they agree. The result differs from $`y`$ in at least two coordinates. If they differ in all three, any step leaves at least two differences. Thus the commutant in question is precisely all diagonal matrices, even for $`L=3,4`$. For $`L=2`$ the same proof holds with three distinct neighbors and doubled bond weight if one uses the displayed positive-step sum.

For any simultaneous minimizer each of its rank-one orbital projectors belongs to $`\mathcal C`$, since the second quantization counts occupation in the minimizing basis. A rank-one diagonal orthogonal projector is a single site. This proves uniqueness up to phases and permutation, including changes of geometric origin and axes.

In the given momentum representation simultaneously diagonalize a Hermitian basis of $`\mathcal C`$ (or take a generic Hermitian member with simple spectrum). Its joint lines recover the orbitals without a supplied Fourier transform. For recovered orthonormal representatives $`u_x`$ compute the diagonal wedge expectations. Their nonzero pairs give precisely the adjacency graph. For the periodic nearest-neighbor cubic promise with $`L\ge3`$, degree six yields dimension three by $`2d`$, and $`N=L^3`$ gives the period. If two-site periods are allowed the binary cube has degree three under the common-period convention. Without a family promise, graph factorizations need not assign unique dimension, for example a four-cycle is also a product of two edges.

## A second entanglement readout

For distinct recovered $`x,y,z`$ make $`u=(u_x+u_y)/\sqrt2`$, $`v=(u_x-u_y)/\sqrt2`$. Start in $`u\wedge u_z`$ and test occupation of $`v`$. The only exit at first order is $`v\wedge u_z`$ with amplitude coefficient $`(w_{xz}-w_{yz})/2`$. Thus the curvature is $`(w_{xz}-w_{yz})^2`$. With fixed $`z`$ this groups the other vertices by adjacency to $`z`$. For $`L\ge3`$ the smaller class is its six neighbors, recovering the graph even without measuring the signs of the pair energies. The commutant argument works more generally whenever every distinct pair has a third vertex distinguishing their pair energies.

## Context and sources

Piazza poses uniqueness and dimensional reconstruction after the one-dimensional example. I use his interaction picture and linear entropy. The one-body commutant and the rotated diagnostic avoid reading individual cancellation terms in a convention-dependent quartic tensor. No preceding Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14685) · [arXiv hep-th/0506124](https://arxiv.org/abs/hep-th/0506124)

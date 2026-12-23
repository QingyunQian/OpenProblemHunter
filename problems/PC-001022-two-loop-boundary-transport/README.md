# PC-1022 | A graph-independent reconstruction from lower orders

We give two equivalent implementations. One uses the tree and one-loop **sums** on moving slices, with an upper bound on their valence. The second obtains the requisite data by opening cycles, specifying the forward continuation and the subtraction order. The distinction between cut data and an absorptive part of just the final four-point function is important.

Use a finite late time $`\tau<0`$, a common UV regulator, an infrared box or lower momentum cutoff for intermediate expressions, and the incoming BD prescription. Work order by order in the specified local interactions, expanding about the prescribed classical background. Strip the vacuum factor. Use canonical fields $`X=a\phi`$, removing the free local endpoint phase. For conformal external legs these are already the falloff-stripped variables. Positive-mass internal species have time-dependent free frequency squared $`k^2+a^2m^2-a''/a`$ with the effective mass convention. They need no mass expansion.

## Data and formula

Set $`\Psi=\exp(iS/\hbar)`$ and $`S=S_0+\hbar S_1+\hbar^2 S_2+\cdots`$. For canonical kinetic terms and polynomial potentials $`V=\sum\hbar^j V_j`$ the exact Schrödinger equation gives

```math
 \partial_tS+\tfrac12(\nabla S)^2+V-\tfrac{i\hbar}2\operatorname{Tr}S''=0.
```

The configuration gradient and trace include momenta and species. With final datum $`X(\tau)=x`$ solve backwards

```math
 \dot X(t)=\nabla S_0(t,X(t)).
```

Use the BD branch of $`S_0`$. For the four-point answer extract the multilinear fourth derivative at $`x=0`$ of

```math
 \boxed{\int_{t_i}^{\tau} dt\,
 \left[\tfrac i2\operatorname{Tr}S_1''-\tfrac12(\nabla S_1)^2-V_2\right](t,X(t)) .}       \tag{1}
```

Add the transported initial $`S_2(t_i,X(t_i))`$ if interactions are present on the initial slice. With free Gaussian initial data and adiabatic preparation it is zero. Take the preparation limit with the original vacuum prescription. Convert back to $`\log\Psi`$ by the factor $`i/\hbar`$ and loop power. Local final counterfunctionals are added at the specified endpoint.

Indeed the operator on $`S_2`$ is exactly $`\partial_t+\nabla S_0\cdot\nabla`$. Its homogeneous solutions are transported initial data. There is no arbitrary function of the final momenta after the initial state is fixed. At order one the same transport has source $`i\operatorname{Tr}S_0''/2-V_1`$. This supplies an independent way of computing the input. With a Hamiltonian counterterm containing momenta, expand the ordered operator conjugated by $`\exp(iS/\hbar)`$, replacing each momentum by $`\nabla S-i\hbar\nabla`$. The only order-two unknown again occurs linearly along the tree Hamiltonian characteristic. Keep ordering contacts in the source. This version uses a perturbatively reduced canonical EFT if higher time derivatives are present.

For polynomial potentials one needs the one-loop kernels only through **six** legs on intermediate slices. In fact $`X(t)=O(x)`$ and solving its Taylor series through degree four needs $`S_0`$ through degree five. In the trace a pair is removed from one kernel. In the product the two original valences sum to at most six. This includes tadpoles. Generating those one-loop data in turn by transport needs tree kernels through eight legs. Thus the result does not require the two-loop two- or three-point function as separate nonlocal input. Their insertions are included by transport. The trace opens a nonseparating contraction and the gradient product sews two one-loop pieces. As a coefficient check, at a fixed slice the part using two one-loop cubic kernels has exactly the three unordered $`2|2`$ partitions, each with coefficient $`-1`$. The six-leg trace has coefficient $`i/2`$.

## Obtaining data from cuts and handling overlapping cycles

The following makes the lower-order input precise when starting with mode unitarity data. Write $`K(t)=u^*(t)/u^*(\tau)`$ and $`P=|u(\tau)|^2`$ for a normalized free positive-frequency mode. On the real contour use the Dirichlet contraction without an extra propagator $`i`$,

```math
 G_{ab}=P[K(t_<)K^*(t_>)-K(t_a)K(t_b)] .
```

For an arrow $`a\to b`$ put $`C_{ab}=P(K^*(t_a)-K(t_a))K(t_b)`$. Then $`G-C`$ is retarded along the arrow by direct substitution. For a directed cycle $`c`$ the product of these retarded functions is zero. At equality the undifferentiated commutator vanishes. Inclusion-exclusion gives

```math
 \prod_{e\in c}G_e=\sum_{\varnothing\ne F\subset c}(-1)^{|F|+1}
 \prod_{e\in F}C_e\prod_{e\in c\setminus F}G_e .                       \tag{2}
```

This is the established [cosmological tree theorem](https://arxiv.org/abs/2308.00680). Each $`C`$ is sewn lower data with opposite spatial momenta, a free power spectrum and the indicated **mode difference**. For massive fields the conjugate mode is defined on the real line first and then analytically continued. A naive real substitution of a negative length is unnecessary. For a tadpole $`C_{aa}=G_{aa}`$.

Deleting any nonempty subset of one simple cycle lowers the sum of cycle ranks by at least one. To see this delete a single nonbridge first. Further deletions never increase cycle rank, even on disconnection. For example for three parallel edges orient 1 and 2 oppositely. The first expansion is $`(C_1G_2+G_1 C_2-C_1 C_2)G_3`$. The first two terms still have one cycle, now involving 3. The last term is already a tree. Reorient the surviving edges as needed, preserving the original symmetry factor. This avoids treating overlapping cycles as independent cuts. Applied at one loop this computes the input of (1) from trees. Applied directly at two loops it is a second reconstruction with graph-resolved lower kernels. The time equation and cutting method are established separately, see [time evolution](https://arxiv.org/abs/2009.07874) and [cutting rules](https://arxiv.org/abs/2103.09832).

## Precision of the assertion

Do these identities first at finite times and regulator. Coincident differentiated lines require the local commutator terms or canonical Hamiltonian ordering. Combine the forward differences before taking the past limit. Growing terms obtained by rotating an isolated negative-frequency leg are not separate BD integrals. In (2) apply the renormalization operation of the **parent** diagram to the sum, with identical loop routing and subtractions for each forest. At a finite regulator every subtraction is linear on the same identity, including nested and overlapping forests. Equivalently retain the regulated one-loop input including its counterterms in (1) and include the order-two counterterms there. Replacing it by only the finite part before the last trace can lose evanescent terms times subdivergences. These prescriptions agree by equality to the same regulated evolution. Then take the renormalized late-time limit or extract the specified late-time expansion. Positive mass alone does not guarantee that all secular logarithms disappear.

The reconstruction uses full lower kernels on the sewing kinematics, or the specified Lagrangian to generate their analytic continuations. The discontinuity of a single integrated late-time observable would not supply these data. In particular a finite one-loop shift of a cubic coupling changes a two-loop exchange through products of lower vertices, despite originating in a local counterterm. Fixing the scheme and the Gaussian preparation is substantive. Formula (1) gives the whole nonlocal coefficient under those specifications, even where a dispersion in one selected variable would leave subtraction functions.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).

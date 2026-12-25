# Sharp density branches with maximal history interference in an isolated charge-conserving chain

Neither complexity criterion ensures the two requirements together. I analyze the product-reference minimization explicitly and give a history obstruction independent of the cost.

Every near-minimizer of Weingarten's product-reference functional on a balanced block cat has two dominant density branches. They are also a good Taylor–McCulloch pair. Nevertheless, a bounded nearest-neighbor Hamiltonian produces an off-diagonal density history term tending to $`-1/4`$, of normalized modulus one. The two paths each have diagonal weight tending to $`1/4`$.

## A state where density selection can be proved

Put $`m`$ spinless fermions on an open chain of $`2m`$ sites. Write $`a`$ for the configuration with the left block full, $`b_0`$ for the right block full, and

```math
\psi=(a+i b_0)/\sqrt2,\qquad Q=m^{-1}\sum_{j=1}^m n_j .
```

The charge is locally conserved by the dynamics below. Compare the two blocks, whose sizes tend to infinity. In the occupation encoding a one-site $`Z`$ distinguishes the components, whereas a circuit with a nonzero cross matrix element has to touch all $`2m`$ sites. The Taylor–McCulloch proxies give $`C_D\le1`$ and $`C_I=m`$ at any fixed nonzero threshold at most one, using a swap of each matched pair for the upper bound. The additive gap diverges.

This criterion also admits decompositions failing density sharpness. Tensor the state with a neutral repetition cat on $`m`$ extra spins. Branch only on the two repetition words. A single spin distinguishes them and cross terms require touching every repetition spin, while both branches retain $`\mathrm{Var}(Q)=1/4`$. Thus pairwise goodness does not force density resolution.

## Product-reference minimization

Return to the original chain. Use Weingarten's number-conserving nearest-neighbor metric, with the unnormalized local Hilbert–Schmidt norm, and fixed penalty $`b>0`$. The argument allows extra fermion flavors of fixed multiplicity and neutral modes. In particular it does not replace the free Slater references by occupation words. For any normalized finite-cost branch $`u`$ in the sector,

```math
\sigma_u(Q)\le\frac1{2\sqrt m}+\frac{2C(u)}m .
```

Indeed a reference Slater determinant has left-count variance $`\mathrm{tr}(K-K^2)\le m/4`$, with $`K`$ the left projector compressed to the occupied orbitals. This follows by diagonalizing that compression and expanding the determinant in left and right orbitals. Neutral product factors make no contribution. Along any admissible path only the crossing bond contributes to the commutator of the generator with the left count. Its operator norm contribution is at most twice the bond Hilbert–Schmidt norm for one flavor, hence at most twice the instantaneous cost. For fixed extra flavors multiply two by their multiplicity and count total fermions. Integrate the Heisenberg equation and use $`\sigma(Q)=\min_c\|(Q-c)u\|`$ with the reference mean. Limits of approximating paths preserve the bound. On-site charge-preserving gates do not affect it.

Let $`p_j,u_j`$ be weights and normalized orthogonal components. Other total-number sectors cannot occur with positive weight and finite cost, by number conservation and orthogonality. The occupation pair has cost $`b\ln2`$. Therefore every sequence within $`o(1)`$ of the infimum satisfies

```math
H(p)\le\ln2+o(1),\qquad
\sum_j p_j C(u_j)^2\le b\ln2+o(1).
```

The largest weight is at least $`\exp[-H(p)]\ge1/2-o(1)`$. Every weight bounded away from zero has bounded complexity and hence vanishing charge width. Set $`x=|\langle a|u_j\rangle|`$, $`y=|\langle b_0|u_j\rangle|`$. The independent-copy formula for variance gives $`x^2y^2\le\sigma_{u_j}(Q)^2`$ from just the two extreme outcomes. Orthogonality implies

```math
p_j=|\langle u_j|\psi\rangle|^2\le (x+y)^2/2\le 1/2+xy.
```

Thus the largest tends to one half. Subtracting its binary entropy from $`H(p)`$ shows that the conditional entropy of the rest tends to zero. Its largest conditional weight tends to one. The two leading branches must each satisfy $`x^2+y^2\to1`$ and $`xy\to0`$, so they approach opposite occupation words up to phases. This controls even decompositions with unboundedly many small terms.

## Autonomous evolution and recombination

Use units with $`\hbar=1`$. With $`\eta=1/(10m)`$ take

```math
D=\sum_{j<2m}(n_j-n_{j+1})^2,\quad
A=\sum_{j<2m}(c^\dagger_{j+1}c_j+c^\dagger_j c_{j+1}),\quad H=D-\eta A .
```

In ordered configurations $`A`$ is adjacency under neighboring exchanges, $`D`$ its degree matrix. This gives $`-D\le A\le D`$ by the sum and difference squares on each edge. Exactly the two block words have degree one. All other degrees are at least two. Reflection of the words commutes with $`H`$. In each parity sector the normalized vector $`v_\pm=(a\pm b_0)/\sqrt2`$ has Rayleigh quotient one for $`m\ge2`$. Its orthogonal complement in that sector has energy at least $`2(1-\eta)`$. The normalized lowest eigenvectors $`w_\pm`$ of energies $`E_\pm`$ therefore satisfy

```math
1-|\langle v_\pm|w_\pm\rangle|^2\le \eta/(1-\eta)
```

by $`H\ge(1-\eta)D`$ and $`E_\pm\le1`$. The exchange graph is connected by adjacent sorting, so positivity of the unique ground vector by Perron–Frobenius gives $`E_+<E_-`$. These facts justify the doublet approximation **uniformly in time**. Replacing each $`v_\pm`$ by its eigenvector evolution with phase $`e^{-itE_\pm}`$ costs at most $`2\sqrt{\eta/(1-\eta)}`$ in norm on that vector.

For $`T=\pi/[2(E_--E_+)]`$, the evolution on the two words is consequently $`(I+iX)/\sqrt2+O(\sqrt\eta)`$ up to a common phase, with $`X`$ their exchange. The chosen cat can itself be approached from $`a`$ after one such period. Use the exact cat for the variational statement. The following history calculation changes by only $`O(\sqrt\eta)`$ if one starts from the product a period earlier.

## Density histories

Let $`P`$ select $`Q>1/2`$. The two history vectors with common final outcome $`P`$ are

```math
P e^{-iHT}P\psi=a/2+O(\sqrt\eta),\qquad
P e^{-iHT}(1-P)\psi=-a/2+O(\sqrt\eta)
```

in the common phase convention. Their inner product tends to $`-1/4`$. The final left probability tends to zero instead of the dephased prediction one half. Replacing the initial projected components by the two leading weighted variational branches changes the vectors by $`o(1)`$ by the overlap result. The remaining orthogonal tail has vanishing total squared norm. This is interference between macroscopically distinct conserved-density histories even when the complexity rule succeeds at selecting the instantaneous profiles. Changing a reference vacuum cannot alter the decoherence functional of the prescribed density projectors. A rule that never resolves these alternatives does not recover those histories either.

The example requires coherent observation on the inverse-splitting scale. A time cutoff, additional dephasing or dynamical mixing hypothesis could change the question. No classical transport equation is needed for the contradiction, since condition (ii) alone fails.

## Context and sources

I use the Slater product convention and bond metric of Weingarten (3.6), (3.8)–(3.17) and the circuit tests of Taylor and McCulloch. The charge-width estimate, near-minimizer argument and their combination with coherent edge tunneling address a different regime from the chaotic chains studied by Wang and Strasberg.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14041) · [arXiv 2105.04545](https://arxiv.org/abs/2105.04545) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2406.15577](https://arxiv.org/abs/2406.15577) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663)

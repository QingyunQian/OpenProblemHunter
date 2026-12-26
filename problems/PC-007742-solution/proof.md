# Three active copies suffice at every higher Lovelock order

Put $`n=N+1`$. In the generalized color-dual prescription the minimum in generic dimension is **three**, including at $`N=4`$. In the critical dimension $`D=2N+1`$ it is **two** if parity-odd gauge factors are admitted. Exactly $`N`$ active copies are possible as well.

I use the prescription of [Carrasco et al., in particular their symmetric contact sector and Eqs. (57)–(60)](https://arxiv.org/pdf/2601.09815). This allows vector and scalar legs, sums over assignments, and a permutation-invariant Mandelstam factor multiplying the target before polynomial decomposition. I give the common factor explicitly. Equivalently its reciprocal is a purely scalar kernel, with all apparent singularities canceled in the total. The gauge building blocks themselves below are polynomial. This distinction matters for the derivative order of individual blocks.

## 1. Amplitude and test polarizations

Use all-outgoing null $`p_i`$ with sum zero and take physical polarizations $`h_i=e_i\otimes e_i`$, $`e_i^2=e_i\cdot p_i=0`$, over the complex numbers. These determine the graviton projection. Indeed on each physical transverse quotient a quadratic vanishing on the null quadric is a multiple of the trace, so the null squares span the traceless symmetric tensors.

In an overall coupling convention fixing the nonzero multiplier to one, the leading Lovelock amplitude is

```math
G=\det\operatorname{Gram}(p_1,\ldots,p_N,e_1,\ldots,e_n).
 \tag{1}
```

To see the normalization freedom and structure, vary the Lovelock action. Its field equation is proportional to

```math
\delta^{\mu\mu_1\nu_1\cdots\mu_N\nu_N}_{\rho\rho_1\sigma_1\cdots\rho_N\sigma_N}
 \prod_{a=1}^N R^{\rho_a\sigma_a}{}_{\mu_a\nu_a}.
```

This follows on varying the vielbein outside the curvature two-forms, with connection variations dropping out by the Bianchi identity and vanishing torsion. At lowest order every curvature contributes a nonzero constant times $`(p_a\wedge e_a)\otimes(p_a\wedge e_a)`$. Contract with the last $`h_n`$. The generalized delta contracts two identical alternating products, giving (1). All permutations of the curvatures give the same sign. Momentum conservation allows any momentum omitted from the list with a sign on each alternating factor, so $`G`$ is symmetric. There are $`2N`$ powers of momentum.

## 2. Ordered polynomial factors

Write $`s_{ij}=p_i\cdot p_j`$. For each $`i`$ choose a different leg $`u(i)\ne i`$ (cyclic successor suffices), and put

```math
T_i=\prod_{j\ne i}s_{ij},\qquad
 v_i=\left(\prod_{j\ne i,u(i)}s_{ij}\right)
 \left(s_{i,u(i)}e_i-(p_{u(i)}\cdot e_i)p_i\right).
```

This is a polynomial contraction of a linear field strength, gauge invariant even before other factors are supplied. It is null. Modulo the momentum span it equals $`T_i e_i`$. Thus

```math
\det\operatorname{Gram}(p_1,\ldots,p_N,v_1,\ldots,v_n)
 =P_0 G,\qquad P_0=\prod_i T_i^2 . \tag{2}
```

Expand the determinant by permutations. In each nonzero monomial draw an edge $`ij`$ for each $`v_i\cdot v_j`$ and an edge from $`i`$ to a fresh dummy vertex for each $`v_i\cdot p_j`$. Keep pure momentum factors and the sign separately. Every true vertex has degree two, from its row and column. There are no loops. Parallel edges are allowed.

The graph consists of paths and cycles. Alternate two colors along each path and even cycle, and use the third color on the last edge of each odd cycle. Each color is a matching, hence the product of contractions of that color is a gauge-invariant block, at most linear in each vector. Treat all legs without a vector in the block as adjoint scalars. Assign the sign and all pure momentum factors to the first block.

There are at least $`n`$ edges. Splitting off individual edges from nonsingleton colors can therefore give **exactly** any prescribed number $`C`$ of nonempty colors from three through $`N`$. This works also when the graph initially used only two. Each leg has a vector in precisely two blocks and is a scalar in every other one. This is the claimed active-copy count, with no scalar-only copy padding.

## 3. Enforcing the color identities

Ordered matchings need not be symmetric separately. Here is a finite polynomial construction removing this problem, using only the single-vertex symmetric color tensor

```math
d_n^{a_1\ldots a_n}=\operatorname{STr}(T^{a_1}\cdots T^{a_n})
```

at sufficiently large color rank. Its graph identities at this multiplicity are invariance under permutations. There are no internal edges carrying Jacobi relations. This is the $`n`$-leg version of the symmetric contact sector, not a claim that the prescription restricted to antisymmetric cubic graphs alone would give the same construction.

Define the momentum polynomials

```math
R_i=\sum_{j\ne i}s_{ij}^2,\qquad
 V=\prod_i\prod_{j\ne i}(R_i-R_j).
```

They distinguish the labels generically for $`n\ge5`$. The allowed Gram space consists of symmetric zero-diagonal matrices with zero row sums, with the rank-$`n-1`$ open set realized by generic momenta in the dimensions here. This open set is nonempty. For example take cyclic-neighbor entries 1 and all other off-diagonal entries $`-2/(n-3)`$. On the nonconstant Fourier modes its eigenvalues are $`2((n-1)\cos(2\pi k/n)+1)/(n-3)`$, nonzero since $`2\cos(2\pi k/n)`$ is an algebraic integer and cannot equal $`-2/(n-1)`$. Each $`R_i-R_j`$ is a nonzero polynomial on the linear space, as seen by supporting a four-point Gram matrix on four labels including $`i`$ and excluding $`j`$. Therefore all required differences and pairings are simultaneously nonzero on a dense open set.

For one monomial of (2) let $`B_c`$ be the ordered block of color $`c`$, with vector slots $`S_c`$. Given actual external vector labels $`I_c`$ of the same size, independently sum each block over all slot bijections $`\pi_c`$ carrying $`S_c`$ onto $`I_c`$. Before expanding and summing, insert the following product:

```math
\prod_{c=2}^C
 \prod_{i=1}^n\prod_{j\ne i}
 \left(R_{\pi_c(i)}-R_{\pi_1(j)}\right).
 \tag{3}
```

Two facts give the result.

* Expand each difference in (3) into its two terms and distribute products. Each summand then factors into momentum weights depending on the slot assignment of **one copy at a time**. Consequently the independent sums are products of blocks

```math
\sum_{\pi_c:S_c\to I_c}
      \pi_c\!\left(B_c\prod_i R_i^{m_{ci}}\right),
```

where the sum is over full bijections respecting that assignment. These are separately permutation covariant, or symmetric within species when the vector labels are held fixed. They obey exactly the contact color symmetry. They are actual local gauge-theory contact structures. Write $`v_i`$ using a field strength, and replace momentum factors by derivatives acting on the indicated field. Covariant derivatives, full field strengths and the invariant symmetric color tensor give a gauge completion whose lowest vertex is the specified symmetrized one. Each scalar slot can be an undifferentiated field if it carries no momenta.
* Before expansion (3) is zero unless all bijections coincide. Indeed if $`\pi_c(i)\ne\pi_1(i)`$ there is a $`j\ne i`$ with $`\pi_1(j)=\pi_c(i)`$. For identical permutations (3) is $`V^{C-1}`$. Now sum over all $`I_c`$ of the required sizes having two vector appearances per external label. Each common bijection occurs once. The result is $`V^{C-1}`$ times the sum over global relabelings of the ordered monomial.

Sum over determinant terms and divide by $`n!`$. By (2) and its permutation symmetry the resulting sum of products is exactly

```math
P_0 V^{C-1}G .
```

This specifies a common symmetric prefactor with no inverses inside the gauge contacts. Division gives the amplitude of (1) at its original derivative order, everywhere by polynomial continuation. For the five-graviton example use the nine-by-nine Gram matrix in (2), five row labels $`R_i`$ and $`C=3`$ or $`4`$. The supplied integer check expands this example, verifies the Ward replacements and both colorings term by term, and tests the synchronization factor on every pair of five-label permutations.

## 4. Why two generically fail

Take $`D>2N+1`$ and a nondegenerate momentum span of dimension $`N`$. Specialize every $`e_i`$ to its orthogonal complement. This leaves null $`e_i`$ whose symmetric zero-diagonal Gram entries $`z_{ij}`$ can be varied freely, since the complement has dimension at least $`n`$. Now

```math
G=\det\operatorname{Gram}(p_1,\ldots,p_N)\det(z_{ij}).
```

With two active copies both must supply a vector at every leg. Within each Lorentz-scalar block there is no nonzero single Levi-Civita contraction since at most $`2N+1`$ independent vectors occur. Pairs of Levi-Civita tensors reduce to metric contractions. Thus every surviving polarization monomial in a block is a perfect matching. The union of two perfect matchings consists only of even cycles, including doubled edges. For odd $`n`$ even one perfect matching is impossible.

For odd $`n\ge5`$ the determinant contains the triangle monomial on three labels times doubled edges on the rest. For even $`n\ge6`$ take two disjoint triangles and doubled edges on the rest. Their coefficients are nonzero since the cycle reversals have the same sign. The independent $`z_{ij}`$ exclude any rewriting by even cycles. Scalar Mandelstam kernels do not alter this obstruction. This proves the generic lower bound, and works for parity-even blocks also at $`D=2N+1`$.

At $`D=2N+1`$ a single allowed parity-odd contact block is

```math
\varepsilon(p_1,\ldots,p_N,e_1,\ldots,e_n).
```

It is gauge invariant and permutation symmetric since each permutation contributes the same sign on the independent-momentum wedge and on the polarization wedge. It is the leading abelian Chern–Simons vertex $`A\wedge(dA)^N`$ with the symmetric invariant color tensor, with the usual nonabelian Chern–Simons completion. Its square gives (1) up to the signature convention. Two copies are necessary just to provide the two vector slots on every leg. Thus the exceptional parity-odd realization of the cubic example persists, while the proposed growth of the generic minimum with $`N`$ does not.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

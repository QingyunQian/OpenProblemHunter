# A joint measurement for the noise

Put $`t=\sqrt d`$, $`\eta=(t+1)/(2t)`$. Let the two rank-one projective measurements be $`A_a=|a\rangle\langle a|`$, $`B_b=|b\rangle\langle b|`$ with independent basis labels. Write $`\mathcal D_B(X)=\sum_b B_bXB_b`$ and similarly for A.

## The generalized parent and the missing condition

Use the generalized-robustness parent of Designolle, Farkas and Kaniewski, specialized to projections. In terms of $`z_{ab}=|\langle a|b\rangle|`$ it is

```math
G_{ab}=\frac{(1+d z_{ab}^2)(A_a+B_b)+2t(A_a B_b+B_b A_a)}
 {4(d+t)} .
```

For positivity the anticommutator is bounded below by $`-z_{ab}(A_a+B_b)`$, by applying $`2|uv|\le |u|^2+|v|^2`$ to its quadratic form. The remaining coefficient is $`(1-t z_{ab})^2`$. This also covers coincident or orthogonal vectors. The row sum is

```math
\sum_b G_{ab}
 =\frac{(2d+4t)A_a+I+d\mathcal D_B(A_a)}{4(d+t)}
 =\eta A_a+(1-\eta)\frac{I-A_a+d\mathcal D_B(A_a)-A_a}{2(d-1)}.
```

The column sum has A and B exchanged. These formulas give normalization. The task is to show that the **two residual measurements themselves have a joint parent**. Positivity of their individual effects would not suffice.

## The unused-label construction

For a pair $`j<k`$ of B labels define $`D_{jk}=B_j-B_k`$. For each outcome pair set

```math
X_{ab}=\frac{1}{d-2}\sum_{\substack{j<k\\ b\notin\{j,k\}}}
 D_{jk} A_a D_{jk}.
```

Each summand is positive. The row sum assigns each pair to all $`d-2`$ unused indices and hence

```math
\sum_b X_{ab}=\sum_{j<k}D_{jk}A_aD_{jk}
 =d\mathcal D_B(A_a)-A_a .
```

Indeed each diagonal sandwich occurs $`d-1`$ times and every ordered off-diagonal sandwich once with a minus sign. The column sum instead uses $`D_{jk}^2=B_j+B_k`$:

```math
\sum_a X_{ab}=\frac{1}{d-2}\sum_{\substack{j<k\\ b\notin\{j,k\}}}
 (B_j+B_k)=I-B_b.
```

For a fixed excluded label $`b`$, each other projector occurs $`d-2`$ times. This is where $`d\ge3`$ enters.

Let $`Y_{ab}`$ be the same construction with A and B interchanged and the outcome indices returned to their original order. Then

```math
H_{ab}=\frac{X_{ab}+Y_{ab}}{2(d-1)}
```

is a joint POVM. The row marginal is exactly the residual fraction in the first section and the column marginal is the other one. Thus $`G`$ and $`H`$ jointly certify feasibility at $`\eta`$ in the stipulated noise model. Operationally $`X/(d-1)`$ first uses the instrument with Kraus operators $`D_{jk}/\sqrt{d-1}`$, then measures A and outputs a uniformly random B label outside the chosen pair. Randomizing the two orders fairly gives $`H`$.

## Sharpness and extension

For mutually unbiased bases let $`\widetilde G`$ be any noisy parent with coefficient $`s`$. By nonnegativity of noise overlaps and the eigenvalues of the sum of two rank-one projectors,

```math
2ds\le \sum_{ab}\operatorname{Tr}[(A_a+B_b)\widetilde G_{ab}]
 \le(1+1/\sqrt d)\sum_{ab}\operatorname{Tr}\widetilde G_{ab}
 =d(1+1/\sqrt d).
```

This proves sharpness with no appeal to numerical optimization. Such pairs exist for every $`d`$ by using the Fourier basis. No uniqueness of the extremizers is required.

The same universal lower bound holds if either or both measurements are classically randomized and postprocessed projective measurements in this dimension. Refine each projective measurement to an orthonormal basis, take independent draws of the two refinements, apply the corresponding joint constructions for $`G,H`$, and postprocess both parents with the same outcome maps. Averaging retains the marginal equations at the same fixed $`\eta`$. This observation makes no assertion about arbitrary measurements outside that class.

## Checks

The program evaluates both parents for identical, Fourier and randomly rotated complex bases in seven dimensions from 3 to 16. It checks positive eigenvalue bounds, normalization and the two marginal identities separately. The proof is exact.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

# Rank collapse and spectral divisibility tests for generalized Pauli dynamics

The core question for a fixed complete MUB system in dimension at least three. I also give a rule for arbitrary common-frame qubit Pauli mixtures with different time dependences.

After the first zero of any eigenvalue at most one basis can survive under P-divisibility. From then on monotonicity suffices even for CP propagation. For the invertible starts I give linear CP inequalities and explicit scalar polynomial P inequalities with precomputable coefficients.

## Rule

Let $`D(X)=I\,{\rm tr}(X)/d`$, $`D_a`$ denote dephasing in basis $`a`$, and $`P_a=D_a-D`$. The $`P_a`$ are orthogonal projections onto mutually orthogonal traceless subspaces. Use the continuous channel family of the question.

For either divisibility require all the following.

1. Each eigenvalue is nonnegative and nonincreasing.
2. At the first zero time, if finite, at most one eigenvalue is nonzero.
3. For all $`s\le t`$ with **invertible start**, put $`r_a=\lambda_a(t)/\lambda_a(s)`$, $`S=\sum_a r_a`$. For CP require $`1-S+d r_a\ge0`$ for every $`a`$. For P use the scalar tests below. The ending time can be singular.

Indeed a positive trace-preserving map contracts trace norm on Hermitians by Jordan decomposition, so absolute eigenvalues decrease and continuity from one fixes signs. The forced propagator from invertible starts is $`D+\sum_a r_aP_a`$. In its normalized Choi matrix each dephasing contributes the projection onto its vectorized diagonal space divided by $`d`$. Those spaces share the identity vector and are otherwise orthogonal. Thus the Choi eigenvalues times $`d^2`$ are $`1+(d-1)S`$ and $`1-S+d r_a`$ with multiplicity $`d-1`$ for each latter value.

## Why only one survivor

Let $`s`$ approach the first zero time from below and fix $`t`$ equal to that time. The forced propagators converge to the orthogonal projection $`E=D+\sum_{a\ {\rm surviving}}P_a`$. It must be positive, unital and trace preserving under P-divisibility. Its Hermitian range is Jordan closed. For a fixed point $`X`$ in this range, $`E(X^2)\ge E(X)^2`$ by compressing the spectral values of $`X`$ against the positive effects obtained by applying $`E`$ to its spectral projections. Equality follows by trace. Polarize to get closure under $`X\circ Y=(XY+YX)/2`$.

If two bases survive, diagonalize the first and phase it so a vector of the second is the all-ones vector divided by $`\sqrt d`$. Its projector $`B`$ and the coordinate projections $`E_i`$ belong to the range. For distinct indices $`4d E_i\circ(E_j\circ B)`$ is the symmetric matrix unit pair. Thus all real symmetric matrices lie in the range. A unit vector $`z`$ of a lost basis has $`zz^*-I/d`$ orthogonal to this range, so $`\operatorname{Re}(zz^*)=I/d`$. The left side is a sum of two real rank-at-most-one matrices. This contradicts $`d\ge3`$.

Conversely, from a singular start with sole surviving direction use $`r_aD_a+(1-r_a)D`$ with its ratio. With no survivor use $`D`$. These are channels, completing the singular extension.

## Scalar P inequalities

For basis projectors $`B_{ai}`$ put $`T_a=\sum_i B_{ai}\otimes B_{ai}`$. For a multi-index $`b`$ of size $`j`$ group all first and all second tensor factors and precompute

```math
c_b=\frac{\operatorname{Tr}[(\Pi_j\otimes\Pi_j)\bigotimes_a T_a^{\otimes b_a}]}{\binom{d+j-1}{j}^2},
 \quad \Pi_j=\frac1{j!}\sum_{\pi\in S_j}U_\pi,\quad c_0=1
```

where $`U_\pi`$ permutes the slots. With $`M=2(d+1)`$ and $`h=M-(1-S)/d`$, require for every integer $`q\ge1`$

```math
\sum_{|b|\le q}\frac{q!}{(q-|b|)!\prod_a b_a!}
 h^{q-|b|}(-1)^{|b|} c_b\prod_a r_a^{b_a} \le M^q .
```

Only eigenvalue data enter after tabulation. Indeed for independent unit vectors $`x,y`$ the rank-one positivity test is $`F=(1-S)/d+\sum r_a\langle x\otimes y,T_a(x\otimes y)\rangle\ge0`$. Each tensor expectation lies in $`[0,1]`$, so $`F\le M`$. The sum is the Haar average of $`(M-F)^q`$ by the symmetric tensor moment identity (unitary invariance, irreducibility on the symmetric power and trace one). If $`F`$ is ever negative, it is bounded above by a negative constant on an open set of positive measure and some inequality fails. This eliminates norm optimization. For a finite option compute a cylindrical algebraic decomposition for the real polynomials $`|x|^2-1,|y|^2-1,F`$ in real and imaginary coordinates with parameters $`r`$ first. Retain parameter cells without a lift of signs $`(0,0,-)`$. This terminates by real quantifier elimination for fixed algebraic bases.

## Mixing

Insert weighted sums of component eigenvalues **before** taking ratios. For qubits drop condition 2. For P only condition 1 is needed since diagonal ratios on surviving axes, zero elsewhere, contract the Bloch ball. For CP apply the same ratio inequalities for every invertible start. Two survivors at first loss are excluded by the limiting CP test on $`(1,1,0)`$. Thus the remaining construction works. This covers arbitrary convex mixtures in the common frame starting at identity.

In higher dimensions even mixing CP-divisible paths can violate P-divisibility. Mix two distinct axes of $`(1-u)I_{\rm map}+uD_a`$ with positive weights and $`u=\min(t,1)`$. Each path propagates by further partial dephasing. The mixture retains both weighted axes at first loss, violating condition 2.

## Context and sources

Siudzińska treats Pauli mixtures and poses the higher-dimensional question. Related works discuss invertibility under mixing and symmetric measurements. The new obstruction is Jordan closure at first rank loss. No earlier Commons answer was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15930) · [arXiv 2104.06489](https://arxiv.org/abs/2104.06489) · [arXiv 2201.03258](https://arxiv.org/abs/2201.03258) · [arXiv 2402.04415](https://arxiv.org/abs/2402.04415)

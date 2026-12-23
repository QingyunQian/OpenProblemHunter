# Exact axis optimization on anticommuting input balls for Pauli channels

[PC-90489](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90489) · [Prior result #4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/5130730e03a492861a02b53ba932e68fe9668f38/problems/PC-090489-pauli-one-use)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For arbitrary block length, even with correlated Pauli noise, if pairwise anticommuting observables have equal absolute channel eigenvalues and admit a common Pauli sign flip, their full input ball has a coherent information optimum at the center or a single Pauli check. Without a common flip we prove this for the antipodal average. This does not give the unrestricted quantum capacity.

## Argument

Let $P_i$ be distinct nonidentity Hermitian Pauli strings on n qubits that pairwise anticommute. Consider
$$
 \rho=(I+rU)/2^n,\quad U=\sum_i u_i P_i,\qquad u_i\in\mathbb R,\quad \sum_i u_i^2=1,\quad 0\le r\le1.
$$
This is physical since $U^2=I$. The following inequality is the main step. Write $L_E(r,U)$ for the complementary output entropy at the center minus the **average** of its two values at opposite inputs. Then for every Pauli mixture
$$
 L_E(r,U)\le\sum_i u_i^2 L_E(r,P_i).
$$
This is an inequality on many simultaneously biased correlations, beyond the single-axis optimization in [#4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332).

### Proof by paired log determinants

In the complete orthonormal operator basis of Hermitian Pauli errors $W_a$ (normalized trace), let D be diagonal with the error probabilities. The environment density is $D^{1/2}(I+rV)D^{1/2}$ where $V_{ab}=2^{-n}\operatorname{Tr}(W_a U W_b)$. Thus V represents left multiplication by U and is a Hermitian unitary, including when some probabilities vanish. Each single-axis matrix $V_i$ is a phased permutation. In every row their occupied columns are distinct.

Put $A=D(D+tI)^{-1}$ for $t>0$. By integrating the scalar log determinant difference as in #4332, the loss in nats is the integral from zero to infinity of
$$
 -\tfrac12\log\det(I-r^2(A^{1/2}VA^{1/2})^2)
 =\tfrac12\sum_{m\ge1}\frac{r^{2m}}{m}
 \operatorname{Tr}(A^{1/2}VA^{1/2})^{2m}.
$$
Take $r<1$ first. All terms are nonnegative. By the Araki–Lieb–Thirring trace inequality for positive matrices A and $VAV$ and power $m\ge1$,
$$
 \operatorname{Tr}(A^{1/2}VAV A^{1/2})^m
 \le \operatorname{Tr}(A^m V A^m V)
 =\sum_i u_i^2\operatorname{Tr}(A^m V_i A^m V_i).
$$
The equality uses the disjoint phased permutations, with no cross terms. For each $V_i$ the inequality is equality because the conjugated diagonal commutes with A. Integrate and use continuity at one. For completeness the trace inequality follows from log majorization. For positive definite B,C, if $B^{m/2}C^m B^{m/2}\le I$ then $C^m\le B^{-m}$, hence $C\le B^{-1}$ by operator monotonicity of the $1/m$ power. Scale and apply on exterior powers to compare products of leading eigenvalues with equality on determinants. Apply convexity of the exponential to the log eigenvalues and pass to singular inputs by continuity.

### Optimizer

The receiver entropy loss is $g(r\sqrt{\sum u_i^2\lambda_i^2})$ for $g(x)=1-h_2((1+x)/2)$, since the channel scales $P_i$ by $\lambda_i$. For common absolute value it is the same for every direction. Thus antipodally averaged coherent information never exceeds the best single-axis value at the **same radius**. If a Pauli anticommutes with all $P_i$, it reverses U and conjugates the environment by a diagonal sign matrix, so averaging changes nothing. This hypothesis holds for linearly independent binary Pauli labels by nondegeneracy of the symplectic form. For instance on two uses of depolarizing noise, $XX,XY,XZ$ all reverse under $ZI$ and have the same eigenvalue.

Along a single axis the maximum is attained at zero or one by #4332. Its entropy-loss representation gives coefficients of the coherent information increment proportional to $\int x^{2m}d\mu-|\lambda_i|^{2m}$ for a probability measure on $[-1,1]$. The increasing power means permit at most a negative-to-positive change, so the derivative has no positive-to-negative crossing. Hence the optimized value on the ball is the maximum of the center and the finitely many single-check projector values, with the antipodal qualification above. In particular for independent depolarizing uses and any independent anticommuting family of a fixed weight all these single-check values coincide by permutation and local Clifford covariance.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.

# Unequal tolerances on an equiangular tight frame

Partial result for PC-15823. The inputs are the projectors and **all** the tolerances. Section 1 characterizes the minimum as the endpoint of the generic SDP log-determinant barrier (central) path in $`d^2+N`$ real scalar variables, with matrix inversions of sizes $`d`$ and $`N`$, whose limit gives the optimum and an optimal channel (including zero tolerances). Because this central-path construction exists for every semidefinite program, it does not give an analytic formula or explicit dependence on the tolerance vector for the general $`(d+1)`$-ray simplex, which remains open. Section 2 proves that in the positive-minimum, positive-tolerance regime every optimizer lives on a common transformed span of the active frame projectors. Section 3 proves explicit closed-form results for the qubit trine ($`d=2, N=3`$), identifying the equality mechanism for the mean bound and solving zero-tolerance boundary cases in elementary terms.

## 1. Formula and reconstruction

Put $`v_k=|P_k\rangle\rangle=\sum_j |j\rangle\otimes P_k|j\rangle`$, $`w=|I\rangle\rangle/d`$, $`V=[v_1,\ldots,v_N]`$ and $`f_k=1-\varepsilon_k`$. Work with the **unnormalized** Choi matrix $`X`$ (trace $`d`$), so the target is $`w^\dagger X w`$ and the probe fidelities are $`v_k^\dagger Xv_k`$.

For $`t>0`$ solve for a positive definite Hermitian $`d`$-by-$`d`$ matrix $`Y`$ and positive numbers $`\lambda_k`$. The recipe uses


```math
\begin{aligned}
D&=Y^{-1}\otimes I,\qquad
R=D-\frac{Dw w^\dagger D}{1+w^\dagger Dw},\\
W&=RV,\qquad
M=\mathrm{diag}(\lambda_k^{-1})-V^\dagger W,\qquad M\succ0,\\
Z&=t^2(R+W M^{-1} W^\dagger).
\end{aligned}
```


The equations that pick the root are


```math
\operatorname{Tr}_{\rm out}Z=I,\qquad
v_k^\dagger Z v_k=f_k-t^4+t^2/\lambda_k\quad(1\le k\le N).
```


There is exactly one admissible root for each $`t>0`$. The answer is


```math
X_*=\lim_{t\downarrow0} Z,\qquad F_{\min}=w^\dagger X_* w.
```


Unvectorize the columns of $`X_*^{1/2}`$ for attaining Kraus operators. The endpoint prescription is algebraic. For instance, clear denominators, enforce positivity by principal minors and take the fiber at $`t=0`$ of the closure of the graph of $`(t,Z)`$ **after** eliminating $`Y,\lambda`$. That fiber is a singleton. Equivalently for an entry threshold $`b`$ test whether solutions with that real coordinate of $`Z`$ above $`b`$ exist for arbitrarily small positive $`t`$. This specifies the endpoint by cuts and can be implemented by real quantifier elimination for algebraic inputs. The algebraic prescription need not be efficient.

### Proof of the formula

Define $`S=Y\otimes I+ww^\dagger-V\,\mathrm{diag}(\lambda_k)V^\dagger`$. Positive $`S`$ and positive weights imply $`Y\succ0`$ by testing a product vector with any first factor and a nonzero second factor orthogonal to its conjugate. Conversely for $`Y\succ0`$, positivity of $`S`$ is exactly $`M\succ0`$ by the Schur complement. Rank-one inversion and then the matrix inversion lemma give $`Z=t^2 S^{-1}`$ as displayed.

Consider the auxiliary strictly concave function on $`S\succ0,\lambda>0`$


```math
-\mathrm{tr}\,Y+\sum_k(f_k-t^4)\lambda_k+
t^2\left(\log\det S+\sum_k\log\lambda_k\right).
```


Strictness follows since the map to $`(S,\lambda)`$ is affine and injective. The domain is nonempty by taking $`Y`$ sufficiently large. The maximum occurs in the interior. Indeed mix the identity channel with a small positive depolarizing fraction to get $`X_0\succ0`$ with all fidelities strictly above $`f_k-t^4`$. The linear part equals


```math
w^\dagger X_0w-\mathrm{tr}(SX_0)-\sum_k \lambda_k(v_k^\dagger X_0v_k-f_k+t^4).
```


It controls $`\mathrm{tr}\,S+\sum_k\lambda_k`$ at infinity, where logarithms grow at most logarithmically. Bounded $`S,\lambda`$ bound $`Y`$, and at a finite boundary the logarithms tend to minus infinity. Differentiation in $`Y`$ and $`\lambda`$ gives precisely the root equations. This also gives an alternative to polynomial elimination for finding the unique branch.

Every $`Z`$ is a channel. The linear part of the auxiliary function is a lower bound on the desired minimum by weak duality, even with the tolerances enlarged by $`t^4`$. The exact difference between $`w^\dagger Zw`$ and this lower bound is $`(d^2+N)t^2`$, by $`SZ=t^2 I`$ and the individual root equations. Compactness and the vanishing relaxation imply every accumulation point is feasible and optimal. For strictly positive tolerances the same proof allows simply deleting the $`-t^4`$ in the root equations and linear part, yielding **feasible** channels with the displayed certified gap.

To see that a unique channel limit exists along the prescribed branch, all equations and inequalities for $`t>0`$ are semialgebraic in real coordinates. By the [Tarski–Seidenberg projection theorem](https://en.wikipedia.org/wiki/Tarski%E2%80%93Seidenberg_theorem) the set of $`t`$ for which any specified real coordinate exceeds a fixed threshold is a finite union of intervals and points. Distinct lower and upper accumulation values would contradict this for an intermediate threshold. The coordinates are bounded by positivity and fixed trace. In projecting before taking closure we allow multipliers to diverge at singular data.

## 2. Structure for a positive optimum

Assume all tolerances are positive and $`F_{\min}>0`$. Take the unrelaxed branch just described. Using a fixed strictly feasible $`X_0`$ in the previous estimate and the vanishing gap shows that $`S,\lambda,Y`$ stay bounded near the endpoint. Pass to any dual limit. It has $`S\succeq0`$, $`\lambda\ge0`$ and attains the primal value. For **every** optimum $`X`$ the gap identity now forces $`SX=0`$, and positive weights require equality of the corresponding probe bounds.

In fact the limiting $`Y`$ is positive definite. The product-vector test first gives $`Y\succeq0`$. If $`x`$ is a unit null vector, every positive-weight ray must be either orthogonal or parallel to $`\bar x`$ by testing $`x\otimes y`$ with $`y\perp\bar x`$. Distinct ETF rays are never orthogonal. Thus if any active ray is parallel there can be just one active ray, impossible because a trace-zero unitary fixing that ray exists (use all $`d`$-th roots of unity as eigenvalues in a suitable basis). It has zero objective and satisfies that single constraint, precluding a positive dual value.

Otherwise all active rays are orthogonal to $`\bar x`$. Adding a multiple of $`x\otimes\bar x`$ to any test vector can cancel its overlap with $`w`$ without changing its overlaps with active rays or its $`Y\otimes I`$ form. Hence $`Y\otimes I\succeq V\,\mathrm{diag}(\lambda)V^\dagger`$. Testing on $`|I\rangle\rangle`$ gives $`\mathrm{tr}\,Y\ge\sum\lambda_k`$, again impossible.

Use the limiting $`R=(Y\otimes I+ww^\dagger)^{-1}`$ and restrict the Gram matrix $`M`$ to the positive-weight indices $`A`$. Directly solving $`Sz=0`$ gives


```math
\ker S=R V_A\ker\!\left(\mathrm{diag}(\lambda_A^{-1})-V_A^\dagger R V_A\right).
```


Thus all optimal Kraus operators belong to a common transformed active frame span. More sharply, their Choi rank is bounded by this Gram nullity. Section 1 recovers actual mixing coefficients through $`Z`$, so there is no residual channel feasibility problem.

## 3. What the mean misses

For each Kraus matrix write $`K_j=a_jI+L_j`$ with $`\mathrm{tr}\,L_j=0`$. Let $`\Pi`$ be Hilbert–Schmidt projection onto the span of $`P_k-I/d`$. Their Gram matrix has constant diagonal $`(d-1)/d`$, constant off-diagonal $`-(d-1)/(d(N-1))`$, and row sums zero. The frame operator is therefore $`N(d-1)/(d(N-1))`$ times $`\Pi`$. Tightness of the probes and the Kraus variance formula give the exact identity


```math
\frac1N\sum_k e_k=\frac{N-d}{N-1}(1-F_e)
+\frac{d-1}{d(N-1)}\sum_j\|(I-\Pi)L_j\|_2^2.
```


Indeed $`\sum_j\|L_j\|_2^2=d(1-F_e)`$, and the mean variance subtracts $`\sum_{j,k}|\mathrm{tr}(P_k L_j)|^2/N`$ from $`\sum_j\|L_j\|_2^2/d`$. Thus equality in the untruncated [Mayer–Knill bound](https://arxiv.org/abs/1805.04491) requires and suffices for an attaining channel to saturate all individual errors and have every $`L_j`$ in the centered span.

For equal tolerances $`\varepsilon`$ the exact answer across the full range is $`\max(0,1-\varepsilon(N-1)/(N-d))`$. In fact the traceless Kraus operators $`d(P_k-I/d)/\sqrt{N(d-1)}`$ give a channel by tightness, with zero process fidelity and identical errors by equiangularity. Mix this channel with the identity to attain the formula.

### Qubit simplex with three distinct errors

Use real trine rays at angles $`\theta=0,\pi/3,-\pi/3`$ in the real state plane. This covers the qubit simplex up to a unitary and phases since the three Bloch vectors are coplanar at 120 degrees. For $`\sum\varepsilon_k\le3/2`$ the mean formula is tight **if and only if** the three square roots $`\sqrt{\varepsilon_k}`$ form a possibly degenerate triangle.

In fact equality requires $`L_j=b_j X_{\rm P}+c_j Z_{\rm P}`$ using the Pauli matrices. The perpendicular output amplitudes for each probe are the vectors $`t_k=b\cos(2\theta_k)-c\sin(2\theta_k)`$ in the Kraus index space. They sum to zero and have lengths $`\sqrt{\varepsilon_k}`$, proving necessity even with complex coefficients. Conversely form a closed planar triangle with these side vectors, using real coefficients. The two trigonometric columns span the zero-sum plane and each has squared norm $`3/2`$, so solve for real $`b,c`$ by transposing the columns and multiplying by $`2/3`$. Then $`\|b\|^2+\|c\|^2=(2/3)\sum\varepsilon_k`$. Use the traceless real Kraus operators just given plus the identity times the square root of one minus this quantity. Anticommutation of the two Pauli matrices proves trace preservation, giving the optimum.

### A strict gap and a scalar solution on a zero-tolerance edge

Let $`\varepsilon_0=0`$ for the first ray. Average the channel with its entrywise conjugate, preserving all tested quantities, and use real Kraus matrices by spectral decomposition. Fixing $`|0\rangle`$ forces all first columns along this ray. Orthogonally mix the Kraus list to make the first columns zero except for the first, which is $`(1,0)^T`$. Trace preservation makes that first matrix $`\mathrm{diag}(1,a)`$ and the remaining matrices have second columns $`(b_j,c_j)^T`$ with


```math
h=1-a\in[0,2],\qquad B=\|b\|^2,\quad C=\|c\|^2=2h-h^2-B,\quad z=b^Tc.
```


Direct substitution yields


```math
e_\pm=\tfrac38(h+B\mp\sqrt3 z),\qquad F_e=1-\tfrac14(2h+B).
```


Consequently set $`q=h+B`$, $`m=(8/3)\min(\varepsilon_+,\varepsilon_-)`$ and vary $`0\le q\le(4/3)(\varepsilon_++\varepsilon_-)`$. For each $`q`$ take the largest $`h\in[0,2]`$ with


```math
h\le q,\quad 3h-h^2\ge q,\qquad
3(q-h)(3h-h^2-q)\ge\max(0,q-m)^2.
```


Skip empty sections. These are at most cubic tests. The answer is one minus a quarter of the largest $`q+h`$. Indeed choosing $`\sqrt3|z|=\max(0,q-m)`$ with sign favoring the tighter probe satisfies both constraints by the sum bound, and the last inequality is exactly the Gram feasibility condition. Any such $`b,c`$ can be taken in two real dimensions.

For $`(0,3/16,3/4)`$ this gives **$`7/16`$**, strictly above the mean bound $`3/8`$. Here $`q\le5/4`$ and $`h\le1`$, since the smaller of the two losses is at least


```math
\tfrac38\left(h-\tfrac12(2h-h^2)\right)=3h^2/16
```


by $`B-\sqrt{3BC}\ge-(B+C)/2`$. Equality is attained by $`a=0,b=1/2,c=\sqrt3/2`$ with one additional Kraus operator. In contrast $`(5/16,5/16,5/16)`$ has the same mean and attains $`3/8`$. These cases distinguish the vector dependence from a bound on the mean alone.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

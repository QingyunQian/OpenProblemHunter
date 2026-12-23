# A rational series for balanced Bell visibility in every even dimension

For PC-005544 we give an effective real-number answer. Its coefficients use only integer arithmetic, finite loops and signs of determinants. There are no unknown constants in the coefficients, no optimization over states, and no unspecified stopping index. The price is very large finite sets. This is a series representation with certified truncation error, **not** a closed form or a numerical improvement to record bounds on Grothendieck constants.

## Formula

For $r=d/2,\ m=r2^j,\ j\ge1$, use the following finite lists.

1. In every choice of $r$ pivot rows, form the $2r$ by $r$ matrix $V$ with the pivot rows equal to the identity in increasing order, and other entries $`(a+ib)/m`$, $a,b=-m,\ldots,m$. List

$$
A=2V(V^*V)^{-1}V^*-I.
$$

Call the list $`A_1,\ldots,A_s`$, retaining duplicates. Thus $`s=\binom{2r}r(2m+1)^{2r^2}`$.
2. List the rows $`\operatorname{vec}(xy^T)^T`$ for all pairs of sign vectors of length $s$. For every invertible stack $R$ of $s^2$ rows, solve $Rv=\mathbf1$ and discard $v$ if any listed row takes value above one on $v$. For each survivor form the Hermitian matrix

$$
H_v=\sum_{a,b=1}^s v_{ab} A_a\otimes A_b.
$$

3. Let $`u_j`$ be $4^{-j}$ times the largest integer $0\le t\le4^j$ for which **all** principal minors of $`4^j I\pm t H_v`$ are nonnegative, for both signs and all survivors. This last loop can use bisection.

An answer for every even $d$ is the absolutely convergent rational series

$$
\boxed{\displaystyle p_{\rm corr}(d)=u_1+\sum_{j=1}^\infty(u_{j+1}-u_j)}.
$$

After stopping at $`u_j`$ one has

$$
(1-4^{-j})^2u_j\ \le\ p_{\rm corr}(d)\ \le\ \min(1,u_j+4^{-j}). \tag{1}
$$

In particular $`j=\lceil(b+1)/2\rceil`$ suffices for absolute error at most $2^{-b}$ for $b\ge1$. For a matching sequence of physical obstructions one may take the eigenstate of a surviving Bell operator of greatest absolute eigenvalue at each level.

## Proof of the finite stopping rule

Write $`p_j`$ for the grid threshold. The sign rows span the entire matrix space and are centrally symmetric. Their polar is a bounded polytope with exactly the vertices generated in step 2, allowing repetitions. Separation says that the scaled correlation matrix is local precisely if it pairs to at most one with all these vertices. Taking all density matrices is equivalent to bounding the largest eigenvalue, and both signs occur. The grid includes a single-correlation bound so $`p_j\le1`$. Since the observables are traceless, mixing with white noise scales the table exactly. This proves $`u_j\le p_j\le u_j+4^{-j}`$, including any finite sublists by restriction.

The useful geometric step is a **quadratic** loss from a grid of mesh $1/m$. For a rank-$`r`$ projector $P$, choose in a basis matrix of its range a minor of largest modulus, and normalize these rows to the identity by right multiplication. Every remaining entry has modulus at most one by row replacement. Rounding the real and imaginary parts produces a listed range $Q$ with

$$
\|(I-Q)P\|\le r/(\sqrt2\,m)=:\delta.
$$

Indeed the coefficient vector for a unit range vector consists of its pivot entries, of norm at most one, and the rounding error has Frobenius norm at most $\delta$. The reverse gap is the same by the singular values of the cross Gram matrix of the two orthonormal frames.

For any Hermitian test $T$ choose $P$ to be a top-half spectral projector and subtract a median eigenvalue from $T$, immaterial on balanced observables. Its positive and negative parts are supported on $P$ and $I-P$, respectively. Thus

$$
\operatorname{Tr}T(2Q-I)\ge(1-2\delta^2)\|T\|_1
=(1-4^{-j})\max_{A\ {\rm balanced}}\operatorname{Tr}TA.
$$

Here the norm is of the median-shifted test. Separation implies the convex hull of the list contains $`(1-4^{-j})A`$ for **every** balanced observable. Simulate each requested setting by its local convex combination, independently on the two sides. This takes a local grid model at $`p_j`$ to a model for arbitrary lists at $`(1-4^{-j})^2p_j`$. The reverse upper bound $`p_{\rm corr}\le p_j`$ uses the grid itself. This proves (1), including absolute convergence by the geometric error estimate.

## Exact limit with quantitative control

Write $`K(l)`$ for the real order-$`l`$ Grothendieck constant and $K$ for the unrestricted one. With $`l=2\lfloor\log_2 d\rfloor+1`$,

$$
1/K(d^2-1)\le p_{\rm corr}(d)\le 1/K(l).
$$

For pure inputs use the real inner product on the complex state space. Alice's vectors $`(A\otimes I)\psi`$ lie in a real subspace of dimension at most $d^2-1$ by traceless Hermiticity. Project Bob's vectors into that subspace and use the unit-ball version by convexity. Mixed states follow by convexity. In the opposite direction use the $2h+1$ anticommuting Pauli strings $`Z^{\otimes j}X_j,Z^{\otimes j}Y_j`$ (meaning $j$ preceding Z factors then the indicated Pauli, $`0\le j<h`$) and $Z^{\otimes h}$ for $`h=\lfloor\log_2d\rfloor`$. Their unit linear combinations and transposes on a maximally entangled state realize the vector products. Pad by balanced signs on the unused even dimension. These arguments refine the dimension comparison of [Acín, Gisin and Toner](https://arxiv.org/abs/quant-ph/0606138).

For completeness $`K(l)\ge(1-2/l)K`$. Project unit vectors by the same iid standard Gaussian $`l`$-row matrix and normalize. The expected rounded product for input inner product $t$ has a power series with nonnegative coefficients summing to one, by expanding $`g/\|g\|`$ in orthonormal Gaussian Hermites and correlating equal degrees. Its linear coefficient is $`(\mathbb E\|g\|)^2/l\ge1-1/l`$ by Gaussian Poincaré. Every remaining power $t^j$ is itself a unit vector product by tensoring, so its Bell contribution is at worst minus $K$ times the classical value. Apply this to ratios tending to $K$. Consequently the exact limit is $1/K$ with absolute error at most $`2/(l-2)`$. Even the limit can be evaluated with just the rational rule above by taking $h$ large enough before choosing $j$.

## Diagnostics and scope

Run **python3 -IB check.py** for the full two-setting polar enumeration, the $X,Z$ Bell spectral test and rational chart diagnostics. These small cases do not execute the enormous full grids. The series uses the general shrinking approach familiar from [finite Werner models](https://arxiv.org/abs/2302.04721), now on the complex Grassmannian with the state removed by a spectral test. The evaluation guarantee concerns exact computability and a modulus, not practical record precision.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).

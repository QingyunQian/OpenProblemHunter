# A witness for full nonnegative rank would require at least ten vertices

For [PC-90548, accepted in proposal #3859](https://github.com/OpenRSI-Foundation/physics-commons/issues/3859#issuecomment-7913411425) we prove by exhaustive integer-checked computation that **no connected simple graph of order 3 through 9 with simple adjacency spectrum has nonnegative rank equal to its order** for the average mixing matrix. This leaves the unrestricted existence question open.

We also give an order-independent sufficient condition in terms of a signed dependence. Background on the matrix and the conic-rank question is in [Coutinho et al.](https://arxiv.org/pdf/1709.03591) and [Coutinho and Guo, Section 4.1](https://arxiv.org/pdf/2404.02236).

## 1. Exact mixing matrices without algebraic eigenvalues

Put $`D_{ij}=(A^i)_{jj}`$ for $`0\le i<n`$, and $`G_{ik}=\operatorname{Tr}A^{i+k}`$. These are integer matrices. Write $`V_{ij}=\lambda_j^i`$ for the eigenvalue Vandermonde, with repeated columns when there are multiplicities. Since $G=VV^T$, nonsingularity is exactly the simple-spectrum test. In that case, writing $`B_{ij}`$ for squared orthonormal eigenvector entries, $D=VB^T$ and

$$
M=BB^T=D^TG^{-1}D.
$$

Indeed the long-time average kills all nonzero frequency differences. The computation keeps a positive common denominator implicit. Since the graph has zero diagonal, the row of $D$ indexed by power one vanishes. Thus an integral $w\ne0$ with $Dw=0$ exists, and $Mw=0$. Equal columns of $D$ imply equal rows of $M$, in which case simply duplicate a row in an identity selector times the other $n-1$ rows.

## 2. A two-center sufficient criterion

For any symmetric nonnegative $M$ annihilating $w$, put $`P=\{i:w_i>0\}`$ and $`N=\{j:w_j<0\}`$, here both nonempty by the constant row of $D$. For a column $x$ of $M$ let $`t=\sum_{i\in P}w_i x_i=\sum_{j\in N}|w_j|x_j`$. If there is a fixed $i\in P,j\in N$ for which

$$
w_i x_i+|w_j|x_j\ge t
$$

for every column, then $`\operatorname{rank}_+M\le n-1`$. Indeed transport $`w_k x_k`$ from each other positive coordinate $k$ to $j$, and $`|w_l| x_l`$ from $i$ to each other negative coordinate $l$. The remaining mass on edge $ij$ is the nonnegative left side minus $t$. Each edge $ab$ of this double star supplies one fixed generator $`e_a/w_a+e_b/|w_b|`$ with $a\in P,b\in N$. Include the unit vectors at zeros of $w$. This gives exactly $n-1$ generators for all the columns. In particular a dependence with a single positive or single negative coordinate always suffices.

## 3. Rational certificates for the remaining graphs

The numerical stage searches for a strictly positive basis with nonnegative combination coefficients. It uses a square-root factor from a numerical eigendecomposition and alternates clipping and orthogonal Procrustes steps. This stage may fail to propose a usable basis. No tolerance in it certifies a factorization.

The accepted witness is computed as follows for the **integer** numerator $C$ of $M$. Round the proposed basis at scale $10^{13}$ to integer matrix $T$ of shape $`n\times(n-1)`$. Choose $j$ with maximal $`|w_j|`$ and orient $`w_j>0`$. Take $`U_i=w_jT_i`$ at all other rows and $`U_j=-\sum_{i\ne j}w_iT_i`$. Check entrywise nonnegativity. Reduce the augmented matrix $`[U\mid C]`$ by integer row operations, eliminating in the first $n-1$ columns only. Demand a positive diagonal left block of size $n-1$, a fully zero last row, and entrywise nonnegative right block. Dividing each pivot row on the right by its positive pivot gives $V\ge0$ with $UV=C$. Divide by the common denominator for $M$. No algebraic approximations enter the acceptance test.

## 4. Coverage

The generator includes disconnected intermediate graphs. Start with the one-vertex graph. Extend each representative by every neighbor set for a vertex of minimum degree in the enlarged graph. Deleting a minimum-degree vertex shows by induction that every class occurs. Color refinement starts from degrees and repeatedly orders the old color and sorted neighbor colors. At stability we minimize the row-mask tuple over within-class permutations, omitting redundant permutations of classes whose members are pairwise interchangeable twins. Equal keys imply isomorphic graphs by construction. Connectivity is tested only when emitting the layer. All routines are included.

|Order|Repeated spectrum|Equal columns|Two centers|Rational basis|Unresolved|
|---:|---:|---:|---:|---:|---:|
|3|1|1|0|0|0|
|4|3|3|0|0|0|
|5|10|11|0|0|0|
|6|58|46|2|6|0|
|7|314|395|24|120|0|
|8|3798|4068|258|2993|0|
|9|51609|83979|3210|122282|0|

Out of 273191 connected classes, 217398 have simple spectrum. All 125401 instances reaching the numerical search were then certified by integer elimination.

## Reproduction

Use Python 3.12 and NumPy (tested with 2.5.5). Run with assertions enabled.

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 audit.py 9
```

The graph-specific random seed is its binary adjacency encoding. Candidates are generated and checked in the same run, so a large witness archive is unnecessary. Different floating-point implementations may follow different searches. A missed certificate prints the graph and fails the run. The supplied [output](counts.txt) records all class totals. The only claimed conclusion concerns orders through nine and the general sufficient criterion.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.

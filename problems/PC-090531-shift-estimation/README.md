# A quantitative MI–NH separation on a ladder and finite-copy persistence

We address [PC-90531](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90531) for two real parameters and identity cost. We give a faithful six-dimensional example with a rigorous strict gap for **every odd copy count**, and a seven-dimensional family with a strict gap at **every finite copy count**. The argument for the latter extends to adding an uninformative flag to any strictly separated model with the symmetry below. We do not settle the universal implication.

We use the symmetric-block NH convention of [Conlon et al.](https://arxiv.org/pdf/2008.02612) and [Hayashi and Ouyang](https://arxiv.org/pdf/2209.05218). For context see the [gap persistence paper](https://arxiv.org/pdf/2208.07386) and the finite-copy [Schur–Weyl reduction](https://arxiv.org/pdf/2610.38299v2). Our argument uses specific reducing subspaces and a direct quantitative obstruction for actual POVMs.

## 1. An additive functional

Write $S$ and $D_i$ for the state and tangents at the point, initially for any copy count. For either feasible moment set, drop centering and local unbiasedness and put

$$H=\sup\left(2\sum_i\operatorname{Tr}(D_i X_i)-\operatorname{Tr}(S K)\right),\qquad K=L_{11}+L_{22}.$$

For MI use the first and second moments of real outcomes of a POVM. For NH keep the full block symmetry and $L\succeq [X_iX_j]$. MI moments satisfy NH by the positive moment matrix for $(1,x_1,x_2)$ integrated against the POVM and Schur complementation. All suprema are finite by faithfulness and $K\succeq X_1^2+X_2^2$.

Suppose the state is invariant and the two tangents transform as the standard plane under quarter turns and a reflection, implemented by unitaries or antiunitaries. For $W=I$ one has

$$H=4/C.$$

Indeed average a strategy over this finite group, also rotating the estimates, leaving the objective unchanged. Conjugation by an antiunitary preserves positivity and all the real pairings. Randomization works for MI and the Schur matrix formulation is convex for NH. The mean is now zero and the sensitivity matrix $(\operatorname{Tr}D_j X_i)$ commutes with both generators, hence is $tI$. The cost is at least $t^2 C$ by rescaling when $t\ne0$, and nonnegative otherwise. Maximizing $4t-t^2 C$ gives the upper bound. Scaling a sequence of unbiased near-minimizers gives the reverse inequality. Positive finite $C$ follows from independent tangents, faithfulness and availability of informationally complete measurements. The symmetry passes to tensor powers.

If $S,D_1,D_2$ are simultaneously block diagonal, **each H is the sum of its block values** using the unnormalized block data. Compressing a POVM gives block POVMs. For NH, compress the full Schur matrix including its identity corner, so the product inequality is retained. Conversely take direct sums of block strategies. There are no blockwise unbiasedness constraints in H. Multiplying a state's and both tangents' blocks by the same positive scalar multiplies the corresponding H by that scalar. Each block difference $H_{\rm NH}-H_{\rm MI}$ is nonnegative, with no symmetry needed on the block.

## 2. The six-level local model

Number levels from zero. Let $S=I_6/6$ and define Hermitian tangents by $D_1+iD_2=B/6$ where $B$ has superdiagonal $(1,2,6,2,1)$ and is zero elsewhere. Use a linear model in a sufficiently small neighborhood of zero. Both tangents are traceless, independent, and the state remains faithful. A diagonal phase progression realizes a quarter turn, and entrywise conjugation reflects the second coordinate.

Write $A=X_1+iX_2$. The unrestricted utility is

$$\frac16(2\operatorname{Re}\operatorname{Tr}B^\dagger A-\operatorname{Tr}K).$$

For NH the exact constraint on $K$ for fixed $A$ is

$$K\succeq AA^\dagger,\qquad K\succeq A^\dagger A.$$

In fact apply the two rows $(1,i),(1,-i)$ as a congruence on the block inequality. The diagonal entries of the difference are the two residuals. The upper off-diagonal entry is $L_{11}-L_{22}+2iL_{12}-A^2$, which can be made zero by choosing the Hermitian real and imaginary parts of $A^2$ for $L_{11}-L_{22}$ and $2L_{12}$. Together with the sum $K$ this specifies valid symmetric Hermitian blocks.

Bound the first three diagonal entries of $K$ by squared row norms of $A$ and the last three by squared column norms. In the selected rows use superdiagonal targets $1,2,3$ and in the selected columns $3,2,1$, with all other entries targeted at zero. The middle entry is selected twice, giving linear coefficient six. Completing squares therefore gives $6H_{\rm NH}\le 2(1+4+9)=28$. Equality holds at

$$A=\operatorname{shift}(1,2,3,2,1),\qquad K=\operatorname{diag}(1,4,9,9,4,1),$$

where shift means the superdiagonal. Thus $C_{\rm NH}=6/7$.

## 3. A uniform deficit for all measurements

Refine a POVM into vectors $v$ with $\int vv^\dagger=I$ and denote its complex estimate by $z=x_1+i x_2$. For general outcome spaces use the trace measure and the columns of the positive square root of the density. Let $w=|z|$ and $t_j=|v_j|$. Each $t_j$ has $L^2$ norm one. The deficit of six times the strategy utility from 28 is exactly the sum of squared $L^2$ norms of

$$z v_0-v_1,\quad z v_1-2v_2,\quad z v_2-3v_3,\quad
\bar z v_3-3v_2,\quad \bar z v_4-2v_3,\quad \bar z v_5-v_4.$$

This is direct expansion using the first moment $\int z vv^\dagger$ and $K=\int |z|^2 vv^\dagger$. Denote the square root of that sum by $\delta$. By the reverse triangle inequality, replacing the factors by their moduli cannot increase any residual norm. In particular

$$\|(w-3)t_2\|_2\le\|(w-3)(t_2+t_3)\|_2\le\sqrt{2}\,\delta$$

by adding the third and fourth real residuals. On $w\le1/4$ the first residual bounds the restricted norm of $t_1$ by $1/4+\delta$. On $w>1/4$ write

$$t_1=\frac23t_2+\frac{wt_1-2t_2}{w}+\frac{2(3-w)t_2}{3w}.$$

The restricted norm is at most $2/3+(4+8\sqrt{2}/3)\delta$. Adding gives $1\le11/12+9\delta$, so $\delta\ge1/108$. This proves

$$H_{\rm NH}-H_{\rm MI}\ge 1/69984,\qquad
C_{\rm MI}\ge\frac{4}{14/3-1/69984}>\frac67.$$

No attainment assumption on the measurement optimum is needed.

## 4. Tensor powers

For the six-level model let $J_{ij}=(-1)^i\,\mathbf1_{i+j=5}$. Both $Y=B$ and $Y=B^\dagger$ satisfy $YJ+JY^T=0$ by the palindromic weights. Consequently the unit vector $\omega=\sum J_{ij}|i,j\rangle/\sqrt6$ is killed by $Y\otimes I+I\otimes Y$ for both choices. At $M=2k+1$ the space of one free factor tensored with $k$ fixed pairs $\omega$ reduces the state and both tangents, since the tangent sums are Hermitian and preserve it. On it the data are exactly the original state and tangents times $6^{-2k}$. By additivity,

$$4/C_{\rm NH}^{(M)}-4/C_{\rm MI}^{(M)}\ge 6^{1-M}/69984.$$

For the all-copy family, use the **same** seven-level model for every $M$, namely $S_\theta'=p S_\theta\oplus(1-p)$ with any fixed $0<p<1$. The one-dimensional summand is an uninformative orthogonal flag. This remains faithful and retains the symmetry. In the tensor power each of the $M$ sectors with exactly one active factor carries the original state and tangents times $p(1-p)^{M-1}$. Hence

$$4/C_{\rm NH}^{(M)}-4/C_{\rm MI}^{(M)}\ge M p(1-p)^{M-1}/69984>0.$$

More generally the same argument uses the original positive utility difference in place of $1/69984$ for any strictly separated two-parameter model with the stated symmetries. This is a finite-copy statement. It gives no positive asymptotic lower limit and does not handle all even powers of the original six-dimensional model.

## Checks

Run `python3 verify.py` with assertions enabled to check the two semidefinite residuals, exact objective, coefficient matching, pair invariance and rational deficit arithmetic. The inequalities above are analytic.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.

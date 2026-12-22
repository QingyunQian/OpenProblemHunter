# PC-7740 | An all-genus cut sector with explicit integrand representatives

Consider the odd-degree Lauricella cut sector with $m=2g+1$ distinct finite branch points, $g>1$,
$$
 P=\prod_{i=1}^m(x-a_i),\quad y^2=P,\quad
 W=\prod_i(x-a_i)^{\epsilon q_i},\qquad
 F=W/y,\quad \alpha_i=-1/2+\epsilon q_i .
$$
The $q_i$ are arbitrary constants. Take all rational numerators and denominators with poles only at the marked points and infinity, and flat twisted closed cycles (or regularized cycles with vanishing IBP boundary terms). This gives a general family of maximal-cut master integrands. The polynomial alone does not specify the dimensional twist or the lower sectors of an uncut integral.

## Weighted letters and IBP

Use the $m$ letters $J_i=\alpha_i\int F\,dx/(x-a_i)$. They lie in the **fixed** hyperplane $\sum_i J_i=0$ because the sum is $\int dF$. To reduce a higher pole apply
$$
 D r=dr+r\sum_i\alpha_i\,d\log(x-a_i).
$$
At order $k+1$ the leading coefficient of $D(x-a_i)^{-k}$ is $\alpha_i-k$. Polynomial powers are removed by $D x^k$ with leading coefficient $k+\sum_i\alpha_i$ for $k\ge1$. Both are invertible as formal series at zero. A rational primitive producing only simple fractions can consequently have neither poles nor positive polynomial degree; its constant part yields just the stated relation. This proves rank $2g$ and also specifies how to project master numerators. For example $D x$ gives $\int F\,dx=-\sum a_i J_i/(1+\sum\alpha_i)$.

For $j\ne i$, differentiation at fixed $x$ and partial fractions give
$\partial_{a_j}J_i=-(\alpha_j J_i-\alpha_i J_j)/(a_i-a_j)$. Translation invariance fixes the missing diagonal derivative. Hence
$$
 dJ_i=\sum_{j\ne i}(\alpha_jJ_i-\alpha_iJ_j)d\log(a_i-a_j)
       =[(B_0+\epsilon B_1)J]_i .
$$
Each pair preserves the fixed hyperplane even for unequal $q_i$. Take any fixed coordinates on it. Let $T$ be the $2g$ by $2g$ matrix obtained at $\epsilon=0$ on a homology basis of the compact curve. It is invertible: these odd differentials have zero residues, and a combination of zero periods has a single-valued meromorphic primitive. Taking its odd part writes it as $r/y$, whose derivative is covered by the preceding IBP argument. Then
$$
 M=T^{-1}J,\qquad dM=\epsilon\,T^{-1}B_1 T\,M .
$$
Only the ordinary zero-regulator periods enter the normalization. For $g=2$ this is the four-component system obtained by taking $m=5$, replacing $J_5$ by $-\sum_{i=1}^4 J_i$, and using the four periods on two A and two B cycles. No regulator-dependent change of hyperplane or integration of an auxiliary finite-regulator system is required.

## Removing the apparent second-kind poles on the curve

The displayed IBP representatives themselves have double poles upstairs. Here is a smooth de Rham version of logarithmic letters, allowing nonholomorphic representatives. Write $\omega_i=\alpha_i\,dx/((x-a_i)y)$, $\nabla=d+d\log W$. At $x=a_i+u^2$, $y=u c_i(u^2)$ with $c_i(0)\ne0$. Pick disjoint branch disks and cutoffs $\chi_i$ equal to one near the centers and zero outside. Use
$$
 \widehat\omega_i=\omega_i-\nabla\left(\frac{\chi_i}{u c_i(0)}\right).
$$
The principal coefficient of the subtraction is $(2\epsilon q_i-1)/c_i(0)=2\alpha_i/c_i(0)$, exactly the double-pole coefficient. Evenness of $c_i$ leaves a regular remainder. Other branch points and the odd-degree infinity are regular for $\omega_i$. Cutoff derivatives are supported on ordinary annuli. The difference after multiplication by $W$ is exact. Apply the same linear combinations $T^{-1}$ to the chosen independent representatives. The redundant sum need only vanish in twisted cohomology.

In particular there is a length grading *on the curve*: put $\eta=\sum q_i\,d\log(x-a_i)$, write $\widehat\omega_i=\omega_{i0}+\epsilon\omega_{i1}$ and normalize $W$ to one at a path start. The order-$k$ coefficient of the primitive is the sum of the iterated integrals with words $\eta^k\omega_{i0}$ and, for $k\ge1$, $\eta^{k-1}\omega_{i1}$ in chronological order. These are the components of a single twisted letter, with the explicit regulator in the second component counted once. Homotopy invariance is for their combination by twisted closedness. In kinematics the normalized transport starting at the identity has exactly length $k$ at order $k$ by its epsilon equation. Boundary constants for general periods are separate input. This distinction prevents assigning spurious purity to an arbitrary integration constant.

The construction concerns regularized cut periods on a smooth parameter patch. It does not give a meromorphic first-kind basis of full de Rham rank, control simultaneous degenerations of the kinematic period matrix, or establish epsilon form after adding arbitrary lower sectors. Compare the genus-two systems of [Canonical Differential Equations Beyond Genus One](https://arxiv.org/abs/2412.02300), the [elliptic integrand program](https://arxiv.org/abs/2512.19370), [leading-singularity analysis](https://arxiv.org/abs/2604.25270) and the [top-pair application](https://arxiv.org/abs/2610.32543).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).

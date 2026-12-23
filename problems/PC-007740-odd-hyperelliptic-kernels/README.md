# Logarithmic growth of a full-period rotation at a branch collision

## Revised result

The full period rotation separates ε but generically creates a log-enhanced simple pole. A convergent local matrix recurrence evaluates the rotated connection and exhibits its monodromy and a nonconstant dual intersection pairing. The cutoff representatives do not construct global logarithmic kernels.

### Collision calculation

Use the weighted letters below, now also allowing $g=1$. Put $`a_1=0,a_2=x`$ and keep all other $`a_j`$ fixed and nonzero. Matrices act on the zero-sum hyperplane $V$ with its induced Euclidean bilinear form. Define

$$
R_{ij}(b)=(e_i-e_j)(b_j e_i^t-b_i e_j^t),\quad P=(e_1-e_2)(e_1-e_2)^t/2,\quad Q=I-P.
$$

Here the local $P$ denotes a projector, distinct from the curve polynomial below. The coefficient of $dx$ in the unrotated system is

$$
B_0=-P/x+H,\quad B_1=R_{12}(q)/x+K,\quad
(H,K)=\sum_{j>2}(R_{2j}(-\mathbf1/2),R_{2j}(q))/(x-a_j).
$$

With $D=Q+P/x$ one obtains $`D^{-1}B_0D-D^{-1}D'=N/x+G(x)`$ where $`N=QH(0)P`$, $N^2=0$, and $G$ is analytic. Explicitly the transformed matrix is $QHP/x+QHQ+PHP+xPHQ$. Take

$$
T=D U(x)(I+N\log x),\quad U_0=I,\qquad
U_k=(k-\mathrm{ad}_N)^{-1}\sum_{j=0}^{k-1} G_j U_{k-1-j}.
$$

The inverse is $`1/k+\mathrm{ad}_N/k^2+\mathrm{ad}_N^2/k^3`$ since the cube vanishes. Convergence near zero follows by majorizing the inverse norm by $C/k$ and comparing with the scalar equation $`u'=C(\sum\|G_j\|x^j)u`$, $`u(0)=1`$. This local fundamental matrix differs from the period basis by a constant right factor on a slit neighborhood. Thus numerical entries in different period conventions need not agree.

Write $`s=q_1+q_2`$, $`S=sP+QK(0)P`$. Then $`xD^{-1}B_1D=S+O(x)`$ since the collision residue maps into $P$. Using $SN=0$, $NS=sN$ gives

$$
xT^{-1} B_1 T = S-sN\log x+O(x(1+|\log x|^2)).
$$

For $`a_j=j-2`$ the $`j`$th entry of $`N(e_1-e_2)`$ is $`1/(2a_j)`$ for $`j>2`$. This shows the log in both ranks 2 and 4, and in all higher ranks. The original regular singular connection has a simple pole. In the rotated frame the coefficient is generally multivalued and fails the meromorphic Fuchsian test. One turn multiplies $T$ on the right by $I+2\pi iN$ and conjugates the rotated matrix accordingly. The unrotated residue eigenvalues are $-1+\epsilon s,0,\ldots,0$ with nonresonant distinct blocks for generic small $\epsilon$ and $s\ne0$, so the local monodromy eigenvalues are $e^{2\pi i\epsilon s},1,\ldots,1$.

In dual logarithmic bases with common pairing sign and $2\pi i$ stripped, the cohomology intersection is $`C=\mathrm{diag}(\alpha)-\alpha\alpha^t/\sum\alpha_i`$. Indeed the local primitive at each puncture divides the logarithmic residue by the local exponent. Finite residues yield the diagonal and infinity contributes the rank-one subtraction. The zero-regulator dual fundamental matrix can be $T^{-t}$ since $`B_0`$ is symmetric. The rotated pairing is $T^{-1} C T$, whose derivative is $`T^{-1}[C,B_0]T`$. For unequal first two weights and a nonzero third weight the commutator with $P$ is nonzero for generic regulator. It is constant at zero regulator only as a consequence of the scalar restriction there.

This uses the classical twisted-cohomology reductions of the Aomoto–Kita, Matsumoto and Brown–Dupont programs discussed in [the intersection analysis, §5.2](https://arxiv.org/abs/2509.17787). Unlike the semi-simple/unipotent separation in [§§2.3 and 4.1](https://arxiv.org/abs/2412.02300), this rotation absorbs the entire period ratio or Siegel period matrix. Order-by-order transport length is automatic and proves no canonical weight statement. The smooth subtraction below depends on arbitrary bump functions. The differential $\eta$ still has simple poles at marked points with nonzero weights. These forms are not global meromorphic kernels of the [elliptic type](https://arxiv.org/abs/2512.19370).

Consider the odd-degree Lauricella cut sector with $m=2g+1$ distinct finite branch points, $`g>1`$,

$$
 P=\prod_{i=1}^m(x-a_i),\quad y^2=P,\quad
 W=\prod_i(x-a_i)^{\epsilon q_i},\qquad
 F=W/y,\quad \alpha_i=-1/2+\epsilon q_i .
$$

The $`q_i`$ are arbitrary constants. Take all rational numerators and denominators with poles only at the marked points and infinity, and flat twisted closed cycles (or regularized cycles with vanishing IBP boundary terms). This gives a general family of maximal-cut master integrands. The polynomial alone does not specify the dimensional twist or the lower sectors of an uncut integral.

## Weighted letters and IBP

Use the $m$ letters $`J_i=\alpha_i\int F\,dx/(x-a_i)`$. They lie in the **fixed** hyperplane $`\sum_i J_i=0`$ because the sum is $\int dF$. To reduce a higher pole apply

$$
 D r=dr+r\sum_i\alpha_i\,d\log(x-a_i).
$$

At order $k+1$ the leading coefficient of $`D(x-a_i)^{-k}`$ is $`\alpha_i-k`$. Polynomial powers are removed by $D x^k$ with leading coefficient $`k+\sum_i\alpha_i`$ for $k\ge1$. Both are invertible as formal series at zero. A rational primitive producing only simple fractions can consequently have neither poles nor positive polynomial degree; its constant part yields just the stated relation. This proves rank $2g$ and also specifies how to project master numerators. For example $D x$ gives $`\int F\,dx=-\sum a_i J_i/(1+\sum\alpha_i)`$.

For $j\ne i$, differentiation at fixed $x$ and partial fractions give
$`\partial_{a_j}J_i=-(\alpha_j J_i-\alpha_i J_j)/(a_i-a_j)`$. Translation invariance fixes the missing diagonal derivative. Hence

$$
 dJ_i=\sum_{j\ne i}(\alpha_jJ_i-\alpha_iJ_j)d\log(a_i-a_j)
       =[(B_0+\epsilon B_1)J]_i .
$$

Each pair preserves the fixed hyperplane even for unequal $`q_i`$. Take any fixed coordinates on it. Let $T$ be the $2g$ by $2g$ matrix obtained at $\epsilon=0$ on a homology basis of the compact curve. It is invertible: these odd differentials have zero residues, and a combination of zero periods has a single-valued meromorphic primitive. Taking its odd part writes it as $r/y$, whose derivative is covered by the preceding IBP argument. Then

$$
 M=T^{-1}J,\qquad dM=\epsilon\,T^{-1}B_1 T\,M .
$$

Only the ordinary zero-regulator periods enter the normalization. For $g=2$ this is the four-component system obtained by taking $m=5$, replacing $`J_5`$ by $`-\sum_{i=1}^4 J_i`$, and using the four periods on two A and two B cycles. No regulator-dependent change of hyperplane or integration of an auxiliary finite-regulator system is required.

## Removing the apparent second-kind poles on the curve

The displayed IBP representatives themselves have double poles upstairs. Here is a smooth de Rham version of logarithmic letters, allowing nonholomorphic representatives. Write $`\omega_i=\alpha_i\,dx/((x-a_i)y)`$, $\nabla=d+d\log W$. At $`x=a_i+u^2`$, $`y=u c_i(u^2)`$ with $`c_i(0)\ne0`$. Pick disjoint branch disks and cutoffs $`\chi_i`$ equal to one near the centers and zero outside. Use

$$
 \widehat\omega_i=\omega_i-\nabla\left(\frac{\chi_i}{u c_i(0)}\right).
$$

The principal coefficient of the subtraction is $`(2\epsilon q_i-1)/c_i(0)=2\alpha_i/c_i(0)`$, exactly the double-pole coefficient. Evenness of $`c_i`$ leaves a regular remainder. Other branch points and the odd-degree infinity are regular for $`\omega_i`$. Cutoff derivatives are supported on ordinary annuli. The difference after multiplication by $W$ is exact. Apply the same linear combinations $T^{-1}$ to the chosen independent representatives. The redundant sum need only vanish in twisted cohomology.

In particular there is a length grading *on the curve*: put $`\eta=\sum q_i\,d\log(x-a_i)`$, write $`\widehat\omega_i=\omega_{i0}+\epsilon\omega_{i1}`$ and normalize $W$ to one at a path start. The order-$`k`$ coefficient of the primitive is the sum of the iterated integrals with words $`\eta^k\omega_{i0}`$ and, for $k\ge1$, $`\eta^{k-1}\omega_{i1}`$ in chronological order. These are the components of a single twisted letter, with the explicit regulator in the second component counted once. Homotopy invariance is for their combination by twisted closedness. In kinematics the normalized transport starting at the identity has exactly length $k$ at order $k$ by its epsilon equation. Boundary constants for general periods are separate input. This distinction prevents assigning spurious purity to an arbitrary integration constant.

The construction concerns regularized cut periods on a smooth parameter patch. It does not give a meromorphic first-kind basis of full de Rham rank, control simultaneous degenerations of the kinematic period matrix, or establish epsilon form after adding arbitrary lower sectors. Compare the genus-two systems of [Canonical Differential Equations Beyond Genus One](https://arxiv.org/abs/2412.02300), the [elliptic integrand program](https://arxiv.org/abs/2512.19370), [leading-singularity analysis](https://arxiv.org/abs/2604.25270) and the [top-pair application](https://arxiv.org/abs/2610.32543).

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).

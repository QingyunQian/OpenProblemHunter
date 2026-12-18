# Finite algebraic root selectors and obstructions for universal simulation thresholds

I give a **partial result** for every integer $d\ge3$: finite real-algebraic (cylindrical algebraic decomposition, CAD) root-selection formulas proving that $c_d$ and $q_d$ are algebraic numbers over $\mathbb{Q}$, an exact $d^2+1$-branch auxiliary-qubit simulation test, attainment of $c_d$, and an explicit strict upper bound $q_d < 1$ with closed-form and finite-dimensional singular-value evaluations. This does **not** numerically evaluate $c_d$ or $q_d$ for any $d \ge 3$, improve the known dimension-independent lower bounds, or exhibit an explicit tight POVM attaining $c_d$ or $q_d$, all of which remain open. Costs of the CAD procedure can be very large, and no efficient evaluation is claimed.

## Input reduction

Set $n=d^2$. Generate $n$ complex columns $v_i$ of length $d$ with real and imaginary coordinates as real variables, and impose $\sum_i v_i v_i^*=I$. Write $M_i=v_i v_i^*$ and allow zero columns. Only these inputs are needed.

Indeed spectrally refine any finite input into rank-one effects. If there are more than $n$ nonzero rays counted with multiplicity, the effects are real linearly dependent. Vary their weights along a dependence until the first zero in either direction. Both directions terminate since the trace forces mixed signs. Interpolate the original family between the endpoints and iterate. Both tasks are affine in the input at **fixed common guarantee** and respect coarse graining. Padding, relabeling, randomization and merging the split outcomes prove the reduction. In particular if any input violates a proposed guarantee then a reduced one does.

## Two explicit polynomials-and-signs tests

In each test $0\le t\le1$. Use the following finite systems, treating complex equalities as pairs of real ones.

**Visibility.** Put $L=(n-1)d^2+1$. For each of $L$ branches take a $d$ by $d$ unitary with columns $u_{\ell j}$, a probability $\pi_\ell$ over branches, and for each $(\ell,j)$ a probability vector $p_{\ell ji}$ over the $n$ labels. Impose
$$
t M_i+(1-t)\operatorname{tr}(M_i)I/d
=\sum_{\ell,j}\pi_\ell p_{\ell ji}u_{\ell j}u_{\ell j}^*.
$$
Orthonormal bases refine all projective measurements. Carathéodory in the affine space of $n$ Hermitian effects summing to identity gives exactly the stated sufficient branch cap.

**Success.** This test only needs $n+1$ branches and real scalar weights on the target rays. Normalize each nonzero $v_i$ to unit direction with projector $P_i$ and put $a_i=\|v_i\|^2$. On a zero column use $P_i=0$ and fix its weights to zero. In each branch take a nonnegative vector $b^\ell$ and let
$$
F_\ell= I-\sum_i b^\ell_i P_i .
$$
Require
$$
F_\ell\succeq0,\quad |\operatorname{supp} b^\ell|+\operatorname{rank}F_\ell\le 2d,\qquad
\sum_{\ell=1}^{n+1}\pi_\ell b_i^\ell=t a_i .
$$
Here $\pi$ is a probability vector. Enumerate allowed support supersets $S$ of size at most $2d$, zero the complement and impose vanishing of the minors of size $2d-|S|+1$ when at most $d$. Positivity uses principal minors. Clear denominators only on the positive-column strata.

To prove equivalence, absorb classical stochastic relabeling into the random choice of deterministic assignments and refine projectors to a basis of $2d$. Compress to the fixed input copy. Each successful effect in a positive-probability branch lies on the target ray by positivity. The compressed rank-one vectors assigned to failure must cover the rank of its effect, giving exactly the budget displayed above. Conversely split $F$ spectrally and take the successful kets $\sqrt{b_i}v_i/\|v_i\|$. Their union is a Parseval frame of at most $2d$ vectors. Pad by zeros and complete its analysis isometry to a unitary, realizing a projective basis with a fixed pure auxiliary qubit. The possible weight vectors have compact union over supports since $b_i\le1$. Their convex hull lives in $\mathbb R^n$, so $n+1$ branches suffice. Averaging automatically gives failure $(1-t)I$. In particular counting just the successful outcomes would give the wrong test.

## Number formula and tight measurements

Here is a root-selection rule using sign-invariant cylindrical algebraic decomposition (CAD) over the rationals. It specifies the numbers without any continuous optimization subroutine or unknown limit.

1. For each test take variable order $t$, input coordinates, simulation coordinates, in that order from base to fiber. Include the input and test polynomials above, $t$ and $t-1$, all simplex conditions and unitary equations. Use the finite Boolean disjunction over supports in the success test. Construct a full sign-invariant CAD. For each input cell above a $t$ cell, label it 1 if the input is invalid or at least one simulation cell above it satisfies the test, and 0 otherwise.
2. In the ordered **point** cells $r_1<\cdots<r_s$ on $[0,1]$ put $g_j$ equal to the product of these input labels over $r_j$. The answer for the given test is the algebraic number
$$
\boxed{\displaystyle \sum_{j=2}^{s}(r_j-r_{j-1})g_j .}
$$
Use the visibility polynomials for $c_d$ and the success polynomials for $q_d$. Endpoints are included because 0 and 1 were inserted. For each fixed input feasibility is closed by compactness and downward closed by mixing with scalar output or certain failure. The intersection over inputs is a closed initial interval. CAD truth invariance forces its right endpoint to be a point cell. This proves the formula.
3. To output **all** tight reduced inputs, take the computed root $r$ as an algebraic constant. With input coordinates now first, then $t$, then simulation variables, retain valid input cells having no successful lift for any $r<t\le1$. This gives precisely the tight frames by an explicit sign test. Output the first cell sample in bottom-to-top stack order as one measurement. Use ordered real roots on sections, midpoints of finite sectors, endpoint shifted by one on half-lines and zero for a whole line. For an arbitrary requested number of outcomes one can likewise test individual tightness using the visibility system with that outcome count, or the same unitary system in dimension $2d$ compressed to its first $d$ rows with the additional flag and affine-space cap $nd^2+1$ for $n$ success labels.
4. If the reduced tight set is empty, this certifies that **no** finite measurement attains the infimum, since the reduction of any particular input uses only finitely many reduced frames. In that case output the first failing input sample at each $t=r+(1-r)/j$, $j=1,2,\ldots$. Their individual optima lie in $[r,t)$. Equivalently one CAD with the positive excess as base variable gives a piecewise algebraic tight family. The branch decision itself takes finite time for each $d$. There is no assumption of continuity at a support change.

For visibility the empty case cannot occur. Suppose a frame $M$ works at $s>t$ and $M'$ is close. Reserve weight $t/s$ for the old simulated measurement at $s$. The remaining effects after subtraction tend to $(1-t/s)\operatorname{tr}(M_i)I/d$. They are positive for nearby inputs, including at originally zero labels where nothing was subtracted. Pick a pivot with positive original trace. The sum of the norms of all nonpivot remainders is strictly below the remaining weight for sufficiently close inputs. For each nonpivot use weight equal to its norm to implement the corresponding normalized binary effect by spectral measurement, routing the complement to the pivot. Send unused weight to the pivot. This proves lower semicontinuity of the optimal visibility, hence attainment on the compact frame space.

## A quantitative obstruction for the auxiliary-qubit test

For any linearly independent $n$-effect rank-one frame let $\sigma = \sigma_{\min}(\mathcal{M}) > 0$ be the least singular value of the real map $\mathcal{M}: x\mapsto\sum_{i=1}^n x_i M_i$ in Hilbert–Schmidt norm ($\|x\|_2 \to \|\mathcal{M}(x)\|_{\mathrm{HS}}$, equivalently $\sigma^2 = \lambda_{\min}(G)$ for the $n\times n$ Gram matrix $G_{ij} = \operatorname{Tr}(M_i M_j)$). Every branch omits at least $d^2-2d$ labels. Writing the failure matrix $F_\ell = I - \sum_i b_i^\ell P_i = \sum_i x_i^\ell M_i$ with $x_i^\ell = 1 - b_i^\ell/a_i$ ($x_i^\ell = 1$ on every omitted label), we have $\|x^\ell\|_2 \ge \sqrt{d^2-2d}$. Its failure matrix therefore has trace at least its Hilbert–Schmidt norm, $\operatorname{Tr} F_\ell \ge \|F_\ell\|_{\mathrm{HS}} \ge \sigma\sqrt{d^2-2d}$. Averaging over $\ell$ with $\sum_\ell \pi_\ell F_\ell = (1-q)I$ gives
$$
q_d\le 1-\sigma\sqrt{d^2-2d}/d<1.
$$
We now **evaluate explicit positive values of $\sigma$** both analytically for every $d \ge 3$ and numerically / in closed form:

1. **Analytical lower bound on $\sigma$ for the stated whitened frame ($\forall d \ge 3$):** Start from the $n = d^2$ linearly independent rank-one matrices formed by the $d$ coordinate outer products $E_{jj} = e_j e_j^*$ and the pair outer products $R_{ij} = (e_i+e_j)(e_i+e_j)^*$, $I_{ij} = (e_i+i e_j)(e_i+i e_j)^*$ for all $1 \le i < j \le d$, and whiten by $S^{-1/2}$ where $S = \sum_{k=1}^n v_k v_k^*$ (diagonal entries $S_{jj} = 2d-1$, off-diagonal entries $S_{ij} = 1 - i$ for $i < j$). For any real coefficient vector $x = (\alpha_j, \beta_{ij}, \gamma_{ij})$, write $A(x) = \sum_j \alpha_j E_{jj} + \sum_{i<j}(\beta_{ij} R_{ij} + \gamma_{ij} I_{ij})$. The off-diagonals satisfy $2\sum_{i<j}|A_{ij}|^2 = 2\sum_{i<j}(\beta_{ij}^2 + \gamma_{ij}^2)$. On the diagonal, $A_{jj} = \alpha_j + s_j$ where $s_j = \sum_{k \neq j}(\beta_{\min(j,k),\max(j,k)} + \gamma_{\min(j,k),\max(j,k)})$, so by Cauchy–Schwarz on each row's $2(d-1)$ terms and summation over $j$, $\sum_j s_j^2 \le 4(d-1)\sum_{i<j}(\beta_{ij}^2 + \gamma_{ij}^2)$. Using $\alpha_j^2 \le 2d\,A_{jj}^2 + \frac{2d}{2d-1} s_j^2$ gives
$$
\sum_{j=1}^d \alpha_j^2 + \sum_{i<j}(\beta_{ij}^2 + \gamma_{ij}^2) \le 2d\sum_{j=1}^d A_{jj}^2 + \left(\frac{1}{2} + \frac{4d(d-1)}{2d-1}\right) \cdot 2\sum_{i<j}|A_{ij}|^2 \le 2d\,\|A(x)\|_{\mathrm{HS}}^2
$$
since $\frac{1}{2} + \frac{4d(d-1)}{2d-1} = 2d - \frac{1}{2(2d-1)} < 2d$ for all $d \ge 1$. Under whitening $M_k = S^{-1/2} v_k v_k^* S^{-1/2}$, $\mathcal{M}(x) = S^{-1/2} A(x) S^{-1/2}$, so $\|A(x)\|_{\mathrm{HS}} \le \|S\|_{\mathrm{op}}\|\mathcal{M}(x)\|_{\mathrm{HS}}$. By Gershgorin's disk theorem, $\|S\|_{\mathrm{op}} \le 2d - 1 + (d-1)\sqrt{2}$. Hence for **every** $d \ge 3$,
$$
\sigma \ge \frac{1}{\big(2d - 1 + (d-1)\sqrt{2}\big)\sqrt{2d}} > 0, \qquad q_d \le 1 - \frac{\sqrt{d-2}}{\big(2d - 1 + (d-1)\sqrt{2}\big)d\sqrt{2}} < 1.
$$
At $d=3$, this elementary analytical bound gives $\sigma \ge \frac{1}{(5+2\sqrt{2})\sqrt{6}} \approx 0.05214$ ($q_3 \le 0.9699$), while direct evaluation of the stated whitened frame Gram matrix gives $\sigma \approx 0.08972$ ($q_3 \le 0.9482$).

2. **Exact closed-form evaluation via symmetric informationally complete (SIC) frames ($d=3$ and SIC dimensions):** Whenever a $d$-dimensional SIC-POVM $\{M_i = \frac{1}{d}|\psi_i\rangle\langle\psi_i|\}_{i=1}^{d^2}$ exists (explicitly, the Hesse SIC in $d=3$ with $|\langle\psi_i|\psi_j\rangle|^2 = \frac{1}{d+1}$ for $i \neq j$), its Gram matrix has exact closed form $G_{ij} = \operatorname{Tr}(M_i M_j) = \frac{1}{d^2}\big(\frac{d}{d+1}\delta_{ij} + \frac{1}{d+1}\big)$, whose eigenvalues are $\frac{1}{d}$ (multiplicity $1$) and $\frac{1}{d(d+1)}$ (multiplicity $d^2-1$). Therefore $\sigma_{\mathrm{SIC}} = \frac{1}{\sqrt{d(d+1)}}$, yielding the sharper exact bound in $d=3$:
$$
\sigma_{\mathrm{SIC}}(d=3) = \frac{1}{2\sqrt{3}} \approx 0.28868 \implies q_3 \le 1 - \frac{1}{2\sqrt{3}}\cdot\frac{\sqrt{3}}{3} = \frac{5}{6} \approx 0.83333.
$$
Both families still yield upper bounds approaching $1$ as $d \to \infty$ (e.g. $1 - O(d^{-3/2})$ for a SIC frame, $1 - O(d^{-3/2})$ analytically for our whitened frame) and do not separate $q_d$ uniformly away from $1$ as $d \to \infty$.

## Comparison with dimension-independent lower bounds

At the other end, the elementary ray-sampling strategy—selecting a rank-one effect with probability $a_i/d$ and measuring $\{P_i, I-P_i\}$—gives $q_d \ge 1/d$ and (by distributing failure outcomes proportionally to traces) $c_d \ge 1/d$. Compared to the **known dimension-independent lower bounds** proved by [Kotowski and Oszmaniec (`arXiv:2501.09339`)](https://arxiv.org/abs/2501.09339)—namely $c_d \ge 0.02$ (Result 1) and $q_d \ge 1/8 = 0.125$ (Result 2)—our elementary $1/d$ bounds are **strictly weaker for every $d > 50$ (visibility) and every $d > 8$ (postselection)** (as already noted in `arXiv:2501.09339` for $c_d \ge 1/d$), and are included only as a self-contained sanity baseline.

The finite script checks the real independence construction, the exact rational coefficients of $\|x\|_2^2 \le 2d\,\|A(x)\|_{\mathrm{HS}}^2$, Gershgorin and numerical whitened-frame values of $\sigma$, the exact $d=3$ Hesse SIC Gram matrix ($\sigma_{\mathrm{SIC}} = 1/(2\sqrt{3})$, $q_3 \le 5/6$), cardinality bounds and omitted-label counts. The exact root formulas are constructive, while no large CAD evaluation or tight measurement example for $d \ge 3$ is claimed.

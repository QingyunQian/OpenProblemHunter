# PC-3684 | Whole-plane enhanced crossing fails for an ordered product

The answer for the stated uniformity and the individual zero factors of [Gadde and Jain, §6, (6.7) and Definition 6](https://arxiv.org/pdf/2502.18033) is **no**. The construction satisfies their Definition 3 (positive $`S`$-matrix: polynomial residues strictly positive for $`t>0`$), and explicitly does **not** claim partial-wave unitarity (Definition 1 Gegenbauer positivity of partial-wave coefficients) or Regge boundedness.

## 1. A necessary two-point test

Write $`L_i(s,t)=(s-f_i(t))A_i(t)`$. Suppose that an ordered factorization as in the question exists. For all sufficiently large $k$ the function

$$
R_k(s,t)=\prod_{i\le k} B_i(s,t)/B_i(t,s)
$$

is bounded on $\mathbb C^2$ by uniform convergence there. It is entire since each denominator is a unit. By Liouville in each variable it is constant, and it equals one on the diagonal. Taking successive quotients shows that **every sufficiently late $`B_i`$ is symmetric**.

At any fixed pair $`(a,b)`$ and its transpose where the numerator is nonzero, convergence of the ordered partial products implies that each individual corrected factor tends to one at both points, by division of consecutive products. Hence

$$
\left|L_i(a,b)/L_i(b,a)\right|\longrightarrow 1. \tag{1}
$$

Multiplicative constants and branch phases of the prescribed pole cancellations do not affect this test.

## 2. A positive amplitude

Take massless external particles. For integers $n\ge 2$ set

$$
d=2n,\quad p_n(x)=\prod_{j=1}^n(x-j)^2,\quad
\epsilon_n=e^{-n^4},\quad V_n(x)=(1+x/n)^{nd}.
$$

With $`X=p_n(s)p_n(t)`$ define

$$
P_n(s,t)=1+\epsilon_n V_n(t) X+\epsilon_n^4 X^2,
\qquad
M(s,t)=-\frac{\Gamma(1-s)\Gamma(1-t)}{\Gamma(2-s-t)}
\prod_{n=2}^\infty P_n(s,t)P_n(t,s).
$$

The multiplier is symmetric, real analytic and entire. On each compact bidisk $`|X|\le(n+C)^{4n}`$ and $`|V_n|\le e^{Cd}`$ for a fixed $C$, so the series of suprema of $`|P_n-1|`$ converges, also after transposition. There are no extra zeros from the infinite tail.

At $s=j\ge1$ every block with $n\ge j$ is identically one. The residue is the polynomial

$$
\frac{\prod_{k=0}^{j-2}(t+k)}{(j-1)!}
\prod_{2\le n<j}P_n(j,t)P_n(t,j),
$$

with empty products one. It is strictly positive for $`t>0`$, since the inserted factors are at least one for real arguments. This verifies all poles by crossing. Multiplication by $`D(s)D(t)`$ with $`D(x)=1/\Gamma(1-x)`$ leaves $`-1/\Gamma(2-s-t)`$ times the entire multiplier. There is no constant zero line. For the polynomial factors this follows also by setting the other argument to 1, when all are one. All moving zeros are lines or algebraic branches of individual polynomials, with only isolated singularities of finite branching on each component. Generic germs on one component stay on it under analytic continuation. Intersections do not allow a jump to a different irreducible component.

## 3. Root scales and unavoidable failure of (1)

Consider **just** the $`s`$-zeros of $`P_n(s,t)`$, for each $n$. Abbreviate $`\epsilon=\epsilon_n`$, $`p=p_n`$, $`V=V_n`$. At finite $t$ the two roots in $X$ solve

$$
1+\epsilon V(t) X+\epsilon^4 X^2=0.
$$

They are finite and nonzero everywhere, including at the zeros of $`p(t)`$. At $t=j\in\{1,\ldots,n\}$ every branch solving $`p(f(t))=X(t)/p(t)`$ goes to infinity with exponent $2/d$ since $p$ is monic of degree $d$. There are no other finite poles. Thus the §6 cancellation for **each** of these branches has modulus $`|p(t)|^{1/d}`$ up to a constant. Finite-valued algebraic branch points require no pole factors.

At $x=0,1/2$ the two $X$ values have the asymptotics

$$
X_-(x)=-\frac{1+o(1)}{\epsilon V(x)},\qquad
X_+(x)=-\epsilon^{-3}V(x)(1+o(1)).
$$

This follows by the quadratic formula or the product of roots, since $`\epsilon^2/V(x)^2\to0`$. Every associated $`f(x)`$ has modulus much larger than $n$. Indeed $`|X/p(x)|^{1/d}`$ grows at least as $`e^{n^3/2-O(\log n)}`$, and lies between $`|f(x)|-n`$ and $`|f(x)|+n`$. For bounded $y$ we obtain, uniformly over these branches and with a common constant per branch suppressed,

$$
|(y-f(x))A(x)|=(1+o(1))
\begin{cases}
e^{n^3/2}(1+x/n)^{-n},& X_-,\\
e^{3n^3/2}(1+x/n)^n,& X_+.
\end{cases}
$$

The numerator is nonzero at $`(0,1/2)`$ and its transpose. Comparing the two points for any branch, the same scale gives limiting modulus ratio $e^{-1/2}$ or $e^{1/2}$, and opposite scales give a ratio tending to zero or infinity. This even allows a permutation of the sheets between the two evaluations. All alternatives stay uniformly away from one for large $n$.

Every ordered enumeration must include infinitely many such factors at arbitrarily late positions, counted with their zero multiplicities. This contradicts (1) independently of the placement of the transposed blocks and the gamma zeros. Other symmetric choices of the pole-clearing units do not change the moving zeros or the nonvanishing at the test points.

## 4. Why grouping the roots would change the test

The displayed polynomial blocks already converge in symmetric pairs. One can also normalize individual roots to obtain ordinary compact convergence on the standard cut charts without the enhanced condition. Here are details to separate these issues.

Use $`\zeta=p(t)^{1/d}`$ and $y=\zeta s$. The polynomial in $y$ determining a root of either scale is $`\prod_{j=1}^n(y-j\zeta)^2=X_\pm`$. On any fixed compact $`t`$-disk, for sufficiently large $n$, $V$ has no zeros and the above quadratic asymptotics hold uniformly with relative error $`O(\epsilon^2/|V|^2)`$. Since $`|\zeta|\le n+C`$, the roots in $y$ are exponentially close in **relative** error to the $d$ respective roots

$$
w_-(1+t/n)^{-n},\quad w_+(1+t/n)^n,\qquad
w_-^d=-\epsilon^{-1},\quad w_+^d=-\epsilon^{-3}.
$$

For instance on relative circles of radius $e^{-n}$ about these model roots, the normalized leading binomial has modulus at least $d e^{-n}/2$, while shifting its linear factors by $j\zeta$ changes it by $`O(d n(n+C)/|y|)`$ there. Rouché gives one root per circle. These estimates include the limiting scaled roots at the poles of $f$.

Multiply each scaled linear factor by $`(-w_\pm)^{-1}\exp(\mp H_n(t))`$, taking the negative exponent for the plus scale, where $`H_n`$ is the degree-$`n`$ Taylor polynomial at zero of $`n\log(1+t/n)`$. Its error on each fixed disk is eventually below $e^{-n}$. The normalized factors differ from one by $`O_C(e^{-n})`$ on compact bidisks. Their product is exactly $`P_n`$ since the exponential factors cancel and the constants multiply to $\epsilon^4$.

For the transposed block use $`D'=d(n+1)`$, $`\xi=p(t)^{1/D'}`$, $y=\xi s$. Its equation becomes

$$
1+\epsilon n^{-nd}\left(\prod_j(y-j\xi)^2\right)(y+n\xi)^{nd}
+\epsilon^4\xi^{2D'-2d}\prod_j(y-j\xi)^4=0 .
$$

Here the first product runs over $j$ only on the factors $`(y-j\xi)^2`$. The model roots satisfy $w^{D'}=-n^{nd}/\epsilon$ and $`\log|w|=n^4/D'+O(\log n)`$. Again the relative circles of radius $e^{-n}$ work. The middle term changes by $`O(D'n(n+C)/|w|)`$ from its leading monomial on them, and the final term is at most $`\exp(-4n^4+O_C(n^3+n^2\log n))`$. The constants $`(-w)^{-1}`$ now suffice and multiply to $\epsilon n^{-nd}$. There are only $`O(n^2)`$ factors per block. Enumerate in blocks and use the ordinary symmetric Weierstrass factors for $`1/\Gamma(2-s-t)`$ interleaved between blocks. On each compact, sufficiently late roots can be labeled by the disjoint model circles on the cut sheets continued from zero. The completed blocks extend across cuts. This explains the role of the nonsymmetric entire normalizations. The impossibility in §§1–3 needs no particular construction of an ordinary ordering.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted session trajectory](trace/session_trajectory_redacted.jsonl) and [research log](trace/log.md).

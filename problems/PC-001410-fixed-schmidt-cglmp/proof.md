# Partial result for PC-1410: Uniform two-sided CGLMP bounds and generic algebraic characterizations

Qingyun Qian · PC-1410

## Results and scope (Partial result)

Let $d\ge3$, let $x_i=\kappa_i^2$ in nonincreasing order (simultaneous Schmidt permutations are free), and let $\eta=1-x_1$. This submission establishes a **partial result** for `PC-1410` (determining a concrete, evaluable exact formula for $I_{\max}$ as an explicit function of the Schmidt coefficients remains open):

1. **Main evaluated bounds (§3 — Dimension-uniform two-sided estimates):** With $h(x,y)=\sqrt{x^2+6xy+y^2}-x-y$, we prove explicit two-sided bounds on $I_{\max} - 2$:
$$
(\sqrt2-1)\eta
\le \frac{d}{d-1}\sum_{i=1}^{\lfloor d/2\rfloor} h(x_{2i-1},x_{2i})
\le I_{\max}-2
\le \min\{2,(2+16d/(d-1))\eta\}.
$$
In particular the optimal violation over the classical bound goes to zero linearly in the discarded Schmidt mass $\eta$, uniformly even as $d \to \infty$.
2. **Generic algorithmic / algebraic characterizations (§§1–2):** Section 1 gives a convergent Toeplitz Fourier enclosure $L_m \le I_{\max} \le L_m + D_m$ with certified error $O(d^2 4^{-j})$ ($m=2^j$), and Section 2 gives a real-root selector $Q(z)$ of degree up to $5^{8d^2}$. **Scope limitation:** Neither the Toeplitz construction in §1 nor the coercive gradient-quotient polynomial $Q$ in §2 uses the specific structure of CGLMP or the Schmidt spectrum (the same recipe applies to maximizing any real polynomial over a product of unitary groups), and neither $Q$ nor $L_m$ is evaluated here for any concrete case (such as the known $d=3$ maximally entangled optimum $\approx 2.8729$). Thus §§1–2 act as an in-principle algorithmic/algebraic characterization rather than an explicit formula in the Schmidt coefficients.

Use four complex $d\times d$ matrices $U_s$ whose columns are basis vectors. For each setting pair use the polynomial probabilities
$|\sum_j\kappa_j\overline{U_{A,j a}U_{B,j b}}|^2$.
Write $F$ for 4 minus $2/(d-1)$ times their sum weighted by the four residue arrays
$[a_1-b_1]_d,[b_1-a_2-1]_d,[a_2-b_2]_d,[b_2-a_1]_d$, respectively. Labels start at 0. This prescription defines a real polynomial also off the unitary locus. On it, $|F|\le4$.

## 1. Fourier matrices and series

Use a fixed triangular complex Givens factorization on each basis. For column $j=1,\ldots,d-1$, eliminate rows $d,d-1,\ldots,j+1$ using adjacent rows $(r-1,r)$ by left multiplication with

$$
\begin{pmatrix}
\cos\theta & e^{i\phi}\sin\theta\\
-e^{-i\phi}\sin\theta & \cos\theta
\end{pmatrix}.
$$

The two angles suffice to kill the lower entry of any pair, including when an entry vanishes. What remains of a unitary is diagonal and consists of irrelevant column phases. Thus use the product of the inverse rotations in elimination order, with independent angles for each basis, and discard the diagonal. This parameterizes all four labelled measurements. Put $N=4d(d-1)$.

Substitute these products into $F$, obtaining $f(\theta)=\sum_k f_k e^{ik\cdot\theta}$ by Laurent multiplication. Each angle occurs in just one factor, so $k\in[-2,2]^N$. Define

$$
T_m=(f_{u-v})_{u,v\in\{1,\ldots,m\}^N},\quad
L_m=\lambda_{\max}(T_m),\quad
D_m=40N(1-\cos(\pi/(m+1))).
$$

Missing coefficients mean zero. The following enclosure is uniform:

$$
L_m\le I_{\max}\le L_m+D_m. \tag{1}
$$

For the lower bound the Rayleigh quotient integrates $f$ against the squared modulus of a normalized Fourier polynomial. For the other direction use a product window centered at a maximizer. In one coordinate its coefficients are $w_j=\sqrt{2/(m+1)}\sin(\pi j/(m+1))$ on $1\le j\le m$, extended by zero, modulated to center at the specified angle. Convolution with its squared Fourier modulus, using normalized Haar measure, multiplies mode $k$ by $\rho_k=\sum_jw_jw_{j+k}$ before translation. The sine recurrence gives $\rho_1=\cos(\pi/(m+1))$. By telescoping translates in $\ell^2$,

$$
1-\rho_k=\tfrac12\|w-\mathrm{shift}_k w\|_2^2\le k^2(1-\rho_1).
$$

Each convolution contracts the supremum norm. At each step every one-variable Fourier coefficient has modulus at most four, so the change is at most $4(2+8)(1-\rho_1)$. Sum over the coordinates. The product-window value is bounded above by $L_m$, proving (1). In particular

$$
I_{\max}=L_1+\sum_{j=1}^{\infty}(L_{2^j}-L_{2^{j-1}}).
$$

Terms are nonnegative by principal compression and the remainder is bounded by $D_{2^j}$. All coefficients of the matrices are explicit quadratic or constant expressions in the input.

## 2. A finite selector

Use the $n=8d^2$ real and imaginary matrix coordinates $X$. Form

$$
P=\sum_s\|U_s^*U_s-I\|_F^2,\qquad
H_t=F-t^{-1}P-t\sum_i X_i^6 .
$$

For a formal $t$ reduce polynomials by repeatedly replacing any $X_i^5$ factor by $\partial_i(F-t^{-1}P)/(6t)$, choosing the smallest available $i$ in each monomial. Each step reduces total degree. On the monomial list $X^b$ with $0\le b_i<5$, put the coefficients of the reduction of $H_t X^b$ in column $b$ of $M(t)$. Define

$$
Q(z)=[t^{\ell}]\det(zI-M(t)),\qquad
\ell=\text{least power with nonzero coefficient polynomial in }z .
$$

Take this least power **after** specializing the Schmidt coefficients. The determinant is a nonzero Laurent polynomial by monicity in $z$. This rule avoids all genericity requirements. The degree of $Q$ is at most $5^{8d^2}$.

List the **distinct real roots** of $Q$. With one root return it. Otherwise let $\Delta$ be the smallest spacing between consecutive roots. Choose the first $m=1,2,4,\ldots$ with $D_m<\Delta$. The answer is

$$
\boxed{\text{the unique real root of }Q\text{ in }[L_m,L_m+D_m].} \tag{2}
$$

No search over measurement settings or continuous feasibility test remains. For algebraic data all steps use exact real algebraic operations and comparisons. For general reals (2) is a mathematical function of exact inputs. The series needs no equality tests of input-dependent coefficients.

**Proof.** At every real stationary point of $H_t$ for $t>0$ the replacements preserve evaluation. The vector of monomial values includes 1 and is a left eigenvector of $M(t)$ with eigenvalue $H_t(X)$. No assertion about multiplicities or complex stationary components is needed.

The unconstrained maximum of $H_t$ exists by the negative sextic. For small $t$ its maximizers stay bounded. Indeed $P\ge c_d\|X\|^4-C_d$ for some positive constants by the singular-value inequality $\|U^*U\|_F^2\ge\|U\|_F^4/d$, and $|F|\le C'_d(1+\|X\|^4)$. Outside a fixed large ball $P$ dominates a positive multiple of $\|X\|^4$, so for small $t$ the score there is negative. A maximizing unitary tuple gives at least $I_{\max}-O_d(t)$ and $I_{\max}\ge2$ by aligned computational bases. On the bounded maximizing sequence $P=O_d(t)$. Every accumulation point is unitary and the penalties are nonnegative, hence $\max H_t\to I_{\max}$. Divide the characteristic identity by $t^\ell$ and take the limit. This gives $Q(I_{\max})=0$ and proves (2) by (1). In particular the polynomial cannot specialize to a nonzero constant.


## 3. What controls the size of the violation?

For deterministic labels the four residues sum to $-1+dk$ with
$k=1_{a_1<b_1}+1_{b_1\le a_2}+1_{a_2<b_2}+1_{b_2<a_1}$.
Their sum lies in $[0,4(d-1)]$, so $k$ is 1, 2 or 3. The deterministic slack $S=2-F_{\rm det}$ is $2d(k-1)/(d-1)$ and lies between zero and $M=4d/(d-1)$.

**Lower bound.** On any two common ordered labels write $+1$ for the smaller and $-1$ for the larger. Expanding those four indicators, their sum is
$3/2-(A_1B_1-A_2B_1+A_2B_2+A_1B_2)/4$.
Thus the two-label Bell value is $2+d(\mathrm{CHSH}-2)/(2(d-1))$. For a pair of Schmidt masses $x,y$ of positive sum set $r=2\sqrt{xy}/(x+y)$. Take Alice observables $Z,X$ and Bob observables $(Z-rX)/\sqrt{1+r^2},(Z+rX)/\sqrt{1+r^2}$. The normalized pair gives CHSH equal to $2\sqrt{1+r^2}$. Take the direct sum of these settings for consecutive pairs, use the same ordering at all four settings and an aligned singleton if needed. The joint measurement projectors are individual rank-one basis outcomes, and the expectation is the mass-weighted sum over blocks. Zero-mass blocks can use arbitrary bases. This gives exactly the asserted lower bound involving $h$.

In fact consecutive pairing optimizes this pair sum. The mixed derivative of $h$ on positive arguments is $8xy/(x^2+6xy+y^2)^{3/2}\ge0$. Thus sorting both arguments in the same order increases the sum by integration over rectangles, also at zeros by continuity. Pairing the two largest with each other and their former partners together cannot decrease the sum, by applying this rule to the two pairs with the largest elements put on opposite sides of the two argument lists. Iterate, padding by zero if necessary. Finally $h(x,y)\ge(2\sqrt2-2)y$ for $x\ge y$ by monotonicity in $x$, and the even masses sum to at least $\eta/2$ by ordering.

**Upper bound.** Fix any four labelled measurements and let $B$ be their Bell operator. Let $D=2I-B$, $e=|11\rangle$ the largest Schmidt product in one-based state indices, and $v=\sum_{j>1}\kappa_j|jj\rangle$. Then $\|v\|^2=\eta$. Draw all four labels independently according to the local state $|1\rangle$. This realizes the pair statistics of $e$, so $\delta=\langle e|D|e\rangle=\mathbb E S\ge0$.

For each setting $s$ with sampled projector $P$, put $p=\langle1|P|1\rangle$ and $z_{s,j}=\langle 1|P|j\rangle/p$ for $j>1$, with zero on null events. These vectors are centered and their second-moment matrices are bounded by the identity. Indeed for any coefficients $a$ the expectation of $|\sum a_j z_{s,j}|^2$ is at most $\sum |a_j|^2$ by projector Cauchy–Schwarz followed by completeness. Define

$$
Y_{st}=\sum_{j>1}\kappa_j z_{A_s,j}z_{B_t,j}.
$$

By conditioning first on one side, $\mathbb E|Y_{st}|^2\le\eta$. Distinct setting pairs are orthogonal in $L^2$ by independence and centering of an unmatched variable. As $S$ is a sum of pair terms and a constant,

$$
\langle e|D|v\rangle=\mathbb E\Big[S\sum_{s,t}Y_{st}\Big].
$$

Indeed in each pair term only the matching $Y$ survives and the denominators cancel the sampling weights. For omitted zero-probability outcomes $\langle1|P=0$. Consequently the modulus is at most $2\sqrt{M\delta\eta}$ by $S^2\le MS$.

Since $B\le4I$, the excess over 2 in the actual state is bounded by
$-x_1\delta+4\sqrt{x_1\delta M\eta}+2\eta\le(4M+2)\eta$
by completing the square. This proves the upper estimate for the optimum without any assumption on the optimizing bases. The product case gives exactly 2.

## 4. Context

[Chen et al.](https://arxiv.org/abs/0802.0125) use a two-dimensional rotation inside a larger system to prove violation. Here the block construction is a lower bound, with a matching order upper bound for arbitrary bases. [Physics Commons #1248](https://github.com/OpenRSI-Foundation/physics-commons/issues/1248) concerns fixed maximally entangled inputs and arbitrary POVMs. We allow arbitrary fixed Schmidt spectra and use the rank-one projective domain of PC-1410. No Fourier optimality of physical measurements is presumed. Fourier analysis in Section 1 concerns the parameter space. The finite root rule is an analytical expression for the value, with no claim of efficient numerical evaluation.

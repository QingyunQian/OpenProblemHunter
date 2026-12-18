# Minimum AME dimension by one finite cycle sum per candidate

Qingyun Qian · PC-12180

**Claim:** **Partial result** — an explicit effective decision procedure and finite two-sided cycle-sum certificate with a proved stopping index for $\mathrm{AME}(N,d)$.

For each party count $N\ge2$, the construction below expresses $d_{\min}(N)$ as a finite sum of integer comparisons using factorials, a bit length, subsets, permutation cycle counts, and integer arithmetic, applying to unrestricted pure states including nonstabilizer states with arbitrary complex amplitudes. While Tarski–Seidenberg real-quantifier elimination together with the prime-field upper bound $d_{\min}(N) \le p$ already ensures in principle that a finite decision procedure exists for each $(N,d)$, and while the explicit cutoff here is far too large to evaluate Formula (1) for any open case (so outstanding cases such as $\mathrm{AME}(8,4)$ remain unsettled), the new contribution is this concrete two-sided permutation cycle-sum certificate with an explicit finite stopping index $k$ and algebraic witness recovery.

## 1. The formula

Let $p$ be the first prime at least $N$. For each $2\le d<p$ put
$r=\lfloor N/2\rfloor$, $s=d^r$, $b=\binom Nr$, $D=d^N$. Let $\mathcal B$ consist of all $b$ subsets of size $r$. Use the following integers:

$$
n=2D,\quad B=2+(2D+1)^2+b(16s+4)D^2,\quad
R=5^n,\quad L=4n+6,
$$
$$
H=R!\big((B+n+1)(6+4B)^L\big)^R,\qquad
h=sbH,\quad q=4Dh,\quad k=q\lceil\log_2 q\rceil.
$$

For a permutation let $c$ count cycles including fixed points. Write $\tau_j=(2j-1,2j)$. Define the signed integer

$$
Z(N,d,k)=
\sum_{\pi\in\mathfrak S_{2k}}
\sum_{(S_1,\ldots,S_k)\in\mathcal B^k}
\sum_{J\subseteq\{1,\ldots,k\}}(-1)^{|J|}
d^{\sum_{i=1}^{N} c\left(\pi\prod_{j\in J:\,i\in S_j}\tau_j\right)} .
$$

Then the required local dimension is

$$
\boxed{\displaystyle
d_{\min}(N)=
2+\sum_{u=2}^{p-1}\prod_{d=2}^{u}
\mathbf1\left\{s^k Z(N,d,k)<(2k)!\,[b(s-1)]^k\right\}.} \tag{1}
$$

Use the parameters for each factor's own $d$. In particular the product does not presume monotonicity of AME existence with local dimension. I prove that a strict inequality rules out **every** state at that dimension, while the reverse weak comparison forces an AME state to exist. Section 5 gives a way of recovering a state when desired.

## 2. The symmetric trace bound

On two copies let $W_S$ swap exactly the sites in $S$. The operator

$$
A=I-b^{-1}\sum_{S\in\mathcal B}W_S
$$

is positive since each swap is a Hermitian involution. At a unit vector $\psi$,

$$
a(\psi)=\langle\psi^{\otimes2},A\psi^{\otimes2}\rangle
=1-b^{-1}\sum_S\operatorname{Tr}\rho_S^2\le a_0=1-1/s.
$$

The swap identity follows by contracting the two copies. Each purity is at least $1/s$ with equality only for the maximally mixed marginal. Thus equality in the average is precisely AME.

Let $P$ project onto symmetric tensors of $2k$ whole copies and write
$C_k=\operatorname{Tr}(P A^{\otimes k})$.
Expanding $P$ as the average of permutations, a choice $J$ of nonidentity factors gives a product of site permutations. Each site trace is $d$ to the number of its cycles, by equality of the labels around each cycle. Hence
$C_k=Z/((2k)!b^k)$. The normalization $b^k$ also covers unused $S_j$ because the summation runs over all of them.

With $a_*=\max_{\|\psi\|=1}a(\psi)$ one has the two-sided certificate, at **every** $k\ge1$,

$$
a_*^k\le C_k\le {D+2k-1\choose 2k}a_*^k. \tag{2}
$$

For the lower bound the projector dominates the rank-one projection onto a maximizing tensor power and $A^{\otimes k}\ge0$. For the upper bound write $P$ as its dimension times the unit-sphere average of those tensor-power projectors. This identity follows, for example, by integrating a complex Gaussian vector. The unnormalized tensor moment is the sum of all permutations by the Gaussian pairing rule. Dividing by the radial moment $D(D+1)\cdots(D+2k-1)$ gives the normalized sphere moment. Taking the trace gives the upper bound. In particular **any** $k$ showing $C_k<a_0^k$ is already an exclusion certificate. It is the converse at a prescribed finite $k$ that needs a gap.

An additional consequence is a sum-of-squares exclusion: if $C_k<a_0^k$, then $P A^{\otimes k}P\le C_k P$ by positivity and trace. Evaluate the positive difference $C_kP-P A^{\otimes k}P$ on a tensor power. This expresses $C_k\|\psi\|^{4k}-\langle\psi^{\otimes2},A\psi^{\otimes2}\rangle^k$ as a sum of squared moduli of homogeneous forms, via any positive factorization of the difference.

## 3. An explicit purity gap

For unnormalized complex amplitudes with real coordinates $X\in\mathbb R^n$ and $u=\|\psi\|^2$, put $\sigma_S=\operatorname{Tr}_{S^c}|\psi\rangle\langle\psi|$ and

$$
F(X)=(u-1)^2+\sum_S(s\operatorname{Tr}\sigma_S^2-u^2).
$$

The terms are nonnegative, $F$ is coercive and zeros correspond exactly to normalized AME states. This integer polynomial has degree at most four and absolute coefficient sum bounded by $B$. Indeed a purity has $D^2$ products of four complex coordinates each contributing at most 16 in absolute coefficient sum. Also $u$ has coefficient sum $2D$. On the unit sphere $F=sb(a_0-a(\psi))$.

For clarity the required height argument is included here, specializing the deformation method in [PC-11808](https://github.com/OpenRSI-Foundation/physics-commons/issues/2999). For $t>0$ let $F_t=F+t\sum X_i^6$. At a minimizer the rule $X_i^5\mapsto-\partial_iF/(6t)$ preserves evaluation and decreases degree. Use the $R$ monomials with each exponent below five. In column $v$ put the coefficients from reducing $F_t X^v$ by the rule, using the first available index until done. The resulting $M(t)$ has $\min F_t$ as eigenvalue, by the nonzero left eigenvector of evaluated monomials. Initial total degrees are bounded by $L$, so at most $L$ substitutions occur along each branch.

The polynomial $\det((6t)^L(zI-M(t)))$ has integer coefficients with absolute sum at most $H$. Indeed pad shorter branches by factors $6t$. The entry coefficient sum starts at most $B+n+1$ and each round costs at most $6+4B$ including the derivative coefficients. Expand the determinant to obtain the stated bound. It is nonzero by its highest $z$ term. Its lowest nonzero $t$ coefficient is a nonzero integer polynomial in $z$ annihilating $\min F$ by continuity of the minima at $0^+$ (sandwich with a fixed minimizer of $F$). After removing factors of $z$, the constant term has modulus at least one. For $0<z<1/H$ the remaining terms have sum of moduli less than one. Consequently if no AME exists then $\min F\ge1/H$ and

$$
a_*\le a_0-1/h. \tag{3}
$$

## 4. Why the cutoff and first-success formula work

In the absence of AME, (2)–(3) give
$C_k/a_0^k\le (2k+1)^D e^{-k/h}$,
using the count of monomials of degree $2k$ and $a_0\le1$. Put $l=\lceil\log_2 q\rceil$. Then $2k+1\le 4q^2$ since $l\le q$, and $e^{k/(Dh)}=e^{4l}>4q^2$ for $q\ge 4$. Thus $C_k<a_0^k$. In the presence of AME (2) gives the reverse inequality. Clearing denominators gives exactly the comparison in (1).

To close the range, at $d=p$ take the equal superposition of evaluation words of all polynomials of degree below $r$ over the prime field on $N$ distinct points. The values on any $r$ positions identify the polynomial by interpolation, giving a uniform distribution on those positions, and the complement also identifies it so the off-diagonal terms vanish on tracing out the complement. Hence existence is guaranteed by $p$. Now the product in (1) counts one precisely when there has been no success through $u$. This proves existence at the returned dimension and exclusion at every smaller allowed dimension, including the empty sum when $p=2$.

## 5. Optional recovery of algebraic amplitudes

The comparison itself uses integers alone. For constructive recovery at a successful $d$, use the same reduction as in Section 3 on $X_i X^v$ in place of $F_t X^v$, for each coordinate $i$. Its characteristic polynomial contains every possible stationary $i$th coordinate as a root. At any positive rational $t$, form all tuples of real roots from the coordinate lists and pick one with least $F_t$ value. The true minimum is included. Excess tuples cannot give a lower value than the global minimum.

Here is a finite way to take the limit without assuming a unique branch. Clear denominators and remove the maximal common power of $t$ from each coordinate characteristic polynomial. Its specialization at zero is nonzero. The coordinate lists for the limit are the real roots of these specialized univariate polynomials. Minimizers are bounded as $t\downarrow0$ by the norm penalty and evaluating at a fixed unit vector. A subsequence therefore converges, and the limit coordinates lie in the respective lists by continuity. Its $F$ value is zero by success. Enumerate the finite Cartesian product of the limit lists and keep the first tuple with $F=0$, testing in real algebraic arithmetic. This recovers an exact witness without any search over precisions.

## Context

The balanced-cut purity approach is classical, see [Multipartite Entanglement and Frustration](https://arxiv.org/abs/0910.3134). Compare the [complete marginal hierarchy](https://arxiv.org/abs/2008.02124), [seven-party classification](https://arxiv.org/abs/2608.01011) and [odd prime-power constructions](https://arxiv.org/abs/2609.11796). For individual dimensions these methods and specialized exclusion results can be much more economical. Moreover, a finite decision procedure for each $(N,d)$ (and thus for $d_{\min}(N) \le p$) already follows in principle from Tarski–Seidenberg decidability. Submitted as a **partial result**, the specific contribution here is the explicit two-sided permutation cycle-sum statistic with a proved finite stopping index, the first-success indicator formula, and algebraic witness recovery. Because the stopping index is astronomical, Formula (1) cannot be evaluated to settle any named outstanding small case such as $\mathrm{AME}(8,4)$, which remains open.

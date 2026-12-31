# PC-91651 · Strict improvement at finite degree for permutation-invariant code lengths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What is the sharp asymptotic length of a permutation-invariant code protecting one qubit?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091651/)

**Partial result**

The liminf is strictly larger than 240/109. In the continuous Laguerre sign program defined below, degree 2(D+1)(D+2)+1 strictly improves the optimal degree-D threshold for every D ≥ 1. In particular the true liminf exceeds even the optimal degree-seven coefficient. The argument uses a finite-order obstruction for atomic Laguerre moments and a strict separation that survives the return to finite spin.

Xiang already proved the all-distance 11/5 leading lower coefficient, stronger than the proposal baseline. The explicit refinement uses Xiang's published rational signs. The strict degree improvement applies to the specified two-polynomial program. No decimal estimate of the degree-145 optimum, characterization of arbitrary two-copy methods or matching family of codes is claimed. The exact liminf remains open.

For the rank-two problem write $d=2t+1$ and
$$
C=\liminf_{t\to\infty}\frac{N(t)}{t^2}.
$$
I obtain
$$
\boxed{C>\frac{240}{109}}.
$$
The previously established all-distance inequality $20n>11d(d+1)$ of [2] implies $C\ge11/5$. The improvement below has two ingredients. A short rational interval estimate strengthens that particular witness. A finite-order separation theorem improves even the **optimal** witness of any prescribed finite degree.

## 1. The degree hierarchy

Use ordinary Laguerre polynomials $L_j(u)=\sum_{i=0}^j\binom ji(-u)^i/i!$. For $p=\sum c_jL_j$ put
$$
Tp=\sum(-1)^j c_j L_j,\qquad q=Tp-p/2.
$$
Let $\delta_D$ be the least $\delta\ge0$ such that some nonzero polynomial of degree at most $D$ satisfies
$$
 p\ge0\quad\text{on }[\delta,\infty),\qquad q\le0\quad\text{on }[0,\infty). \tag{1}
$$
For $D\ge1$ a minimum exists. Indeed $p=u-4$ works at $4$, and we may normalize the coefficient vector to the unit sphere and take a converging minimizing subsequence. The sign at a moving endpoint follows by continuity. Also $\delta_D>0$, since integration against $e^{-u}du$ on the positive half-line gives $\int q e^{-u}du=\tfrac12\int p e^{-u}du$, which is incompatible with (1) at zero.

**Theorem.** For every $D\ge1$, with $M=2(D+1)(D+2)+1$,
$$
\delta_M<\delta_D,\qquad C\ge\frac{8}{\delta_M}>\frac{8}{\delta_D}. \tag{2}
$$

### A finite-order obstruction

Suppose $\sigma$ is a positive measure on $k\ge1$ distinct points $y_i\ge0$ with masses $a_i>0$. Its odd Laguerre moments cannot all vanish up to degree $2k(k+1)-1$.

To prove this, let $F(z)=\int\sum_{j\ge0}L_j(y)z^j\,d\sigma(y)$. Summing the binomial series gives
$$
 F(z)=\frac1{1-z}\sum_i a_i e^{-y_i z/(1-z)}.
$$
If those odd moments vanished, $F(z)-F(-z)$ would vanish to order at least $2k(k+1)$ at zero. Substitute $z=w/(1+w)$ and divide by $1+w$. Then
$$
 G(w)=\sum_i a_i e^{-y_i w}
 -\frac1{1+2w}\sum_i a_i e^{y_iw/(1+2w)}
$$
has at least that order. Apply $\mathcal A=\prod_i(\partial_w+y_i)$, which kills the first sum and loses at most $k$ orders. In the coordinate $v=(1+2w)^{-1}$ the second sum with its prefactor is $\sum_i a_i e^{y_i/2} v e^{-y_i v/2}$. Each application of $\partial_w=-2v^2\partial_v$ raises the degree of the polynomial multiplying an exponential by at most two and preserves divisibility by $v$. Thus $(\mathcal A G)/v$ is annihilated by
$$
 \prod_i(\partial_v+y_i/2)^{2k+1}.
$$
It vanishes at $v=1$ to order at least $2k(k+1)-k=k(2k+1)$, the order of this monic differential equation. Uniqueness gives $\mathcal A G=0$, then $G=0$ by the same argument at $w=0$. This would make $F$ even throughout the unit disk. As $z\uparrow1$, $F(-z)$ has a finite positive limit whereas $F(z)$ goes to infinity if zero is an atom and to zero otherwise. This proves the obstruction.

### Strict separation

Fix an optimal $p$ at $\delta_D$, and put $b_j=(-1)^j-1/2$. Take the union of two compact curves in $\mathbb R^{M+1}$, indexed by $j=0,\ldots,M$,
$$
 \left(\frac{L_j(u)}{(1+u)^M}\right)_j,\quad \delta_D\le u\le\infty,
 \qquad
 \left(\frac{-b_j L_j(u)}{(1+u)^M}\right)_j,\quad 0\le u\le\infty.
$$
At infinity both vectors point along the negative last coordinate because $M$ is odd.

Suppose their convex hull contained zero. Use a finite convex combination. Pairing with the coefficient vector of $p$ padded by zeros, all summands are nonnegative, so every finite point carrying weight is a zero of $p$ on the first curve or of $q$ on the second. Neither polynomial is identically zero. Each has at most $(D+1)/2$ distinct roots in its respective half-line, since each interior root has even multiplicity and there is only one finite endpoint.

Absorb the factors $(1+u)^{-M}$ into the finite weights to obtain positive measures $\rho,\mu$ on the first and second domains. Some finite weight is necessary by the signs at infinity. The coordinates below $M$ give
$$
 \int L_j\,d\rho=b_j\int L_j\,d\mu,\qquad 0\le j<M.
$$
Consequently $\sigma=\rho+3\mu/2$ is nonzero, has at most $D+1$ atoms, and annihilates every odd Laguerre moment through degree $M-1$. This contradicts the obstruction.

Compact convex separation now gives a polynomial $h$ of degree at most $M$ and $\eta>0$ such that $h\ge\eta(1+u)^M$ on the first domain and $h/2-Th\ge\eta(1+u)^M$ on the second. By continuity we can move the first endpoint a positive distance to the left and retain both bounds with $\eta/2$. In particular $\delta_M<\delta_D$.

## 2. From strict signs to code length

Here is a derivation of the two-copy identities needed for transfer, following the spin-projector framework of [2]. It fixes the scale of $u$ in (1).

Let $H=\operatorname{Sym}^n(\mathbb C^2)$, with spin $n/2$ generators $J_i$. The conjugation representation on $\operatorname{End} H$ contains one copy of each integer spin $\ell=0,\ldots,n$ by Clebsch–Gordan decomposition. In each sector take a Hilbert–Schmidt orthonormal Hermitian basis $F_{\ell a}$. Define
$$
 A_\ell=\sum_a|\operatorname{Tr}(PF_{\ell a})|^2,\qquad
 B_\ell=\sum_a\operatorname{Tr}(PF_{\ell a}PF_{\ell a}).
$$
The traceless part of each rank-two compression has squared norm equal to its contribution to $B_\ell-A_\ell/2$. Hence this difference is nonnegative and vanishes for $\ell<d$. Indeed the spin-$\ell$ sector is generated by rotations of its nonzero highest weight vector $J_+^\ell$, a sum of operators of weight at most $\ell$. Each compression is scalar by the hypothesis.

In $H\otimes H$ denote by $T_j$ the projector onto total spin $n-j$ and put $E_j=T_j/r_j$, $r_j=2(n-j)+1$. Swap $S$ has eigenvalue $(-1)^j$ there, as is also seen from the highest weight vector in the two binary-form factors with $j$ antisymmetric determinants. On operators let
$$
 \mathcal L X=\frac{n(n+2)}2 X-2\sum_i (I\otimes J_i)X(I\otimes J_i).
$$
This is the second-leg conjugation Casimir. It has eigenvalue $\ell(\ell+1)$ on second-leg spin $\ell$. The operators $I\otimes J_i$ transform as a vector, so they connect total spins differing by at most one. In each sector their compression is half the total spin generator by swap symmetry. Consequently
$$
 \mathcal L E_j=\alpha_j E_{j-1}+\beta_j E_j+\gamma_j E_{j+1},\qquad
 \beta_j=\tfrac12\big[(2j+1)n-j(j-1)\big].
$$
Indeed $\mathcal L$ preserves rotational invariants, and the diagonal contribution subtracted from $n(n+2)/2$ is $(n-j)(n-j+1)/2$. The remaining entries follow from zero trace and self-adjointness, giving $\alpha_0=0$, $\gamma_j=-\beta_j-\alpha_j$ and $\alpha_{j+1}=\gamma_j r_j/r_{j+1}$. Thus for each fixed $j$ we have $\alpha_j/n\to-j/2$ and $\gamma_j/n\to-(j+1)/2$.

For fixed degree and large enough $n$, solve the recurrence successively for $E_{j+1}$ to write $E_j=R_{j,n}(2\mathcal L/n)E_0$. The polynomials start with $1,1-u$ and converge coefficientwise to $L_j(u)$, by
$$
 (j+1)L_{j+1}=(2j+1-u)L_j-jL_{j-1}.
$$
By averaging over unit qubit directions $\theta$, $E_0$ equals the average of $\big(|\theta^{\otimes n}\rangle\langle\theta^{\otimes n}|\big)^{\otimes2}$. This follows from irreducibility on total spin $n$. Schur orthogonality on the real Hermitian basis therefore gives $E_0=\sum_{\ell,a}w_\ell F_{\ell a}\otimes F_{\ell a}$, with $w_\ell\ge0$ the scalar second moment in sector $\ell$ and $w_0>0$.

Trace $E_j$ and $S E_j$ against $P\otimes P$. Since $\operatorname{Tr}((X\otimes Y)S)=\operatorname{Tr}(XY)$, for $u_\ell=2\ell(\ell+1)/n$ this gives
$$
 \sum_\ell w_\ell R_{j,n}(u_\ell)B_\ell
 =(-1)^j\sum_\ell w_\ell R_{j,n}(u_\ell)A_\ell .
$$
For any strict separator $h=\sum h_j L_j$ as above, set $h_n=\sum h_jR_{j,n}$, $q_n=\sum b_jh_j R_{j,n}$. Then
$$
 \sum_\ell w_\ell h_n(u_\ell)(B_\ell-A_\ell/2)=
 \sum_\ell w_\ell q_n(u_\ell) A_\ell . \tag{3}
$$
Coefficientwise convergence at bounded degree gives uniform convergence after division by $(1+u)^M$ on $[0,\infty)$. Thus the strict signs transfer for all large $n$. If $2d(d+1)/n\ge\delta_D$, the left side of (3) is nonnegative while the right is strictly negative by $w_0 A_0>0$. This proves $C\ge8/\delta_D$ for **every** $D$ since $d/t\to2$ and necessarily $n\ge d$. Applying this also to $M$ proves (2).

## 3. Explicit rational improvement

Use the degree-seven witness in [3], in ascending Laguerre order with coefficients
$$
 10^{-6}(-1000000,-355435,-25930,25586,8127,-9460,-7580,-2030).
$$
The prior sign input is the pair of certified polynomial inequalities in [2,3] for this vector, $p_n\ge0$ for $u\ge40/11$ and $-q_n\ge0$ for $u\ge0$ at $n\ge8$, with $p_n,q_n$ defined as in (3). In [3] the argument is $nu/2$ before rescaling. The data entry gives separate sums of squares plus the shifted variable times sums of squares for each power of $n-8$, after clearing positive denominators. Taking coefficientwise limits proves the same weak signs for $p,q$. Only these two signs from that certificate are needed.

The first interval extends down to $109/30$. Here are rational details, with terminating decimals exact. At $u=40/11$, the recurrence gives
$$
 L_1=-29/11,\quad L_2\le.339,\quad L_3\ge1.911,\quad L_4\ge1.353,
 \quad L_5\le-.077,\quad L_6\le-1.222,\quad L_7\le-1.568 .
$$
These bounds follow successively by using integers $H_j=11^j j! L_j(40/11)$ with $H_0=1,H_1=-29$ and $H_{j+1}=(22j-29)H_j-121j^2H_{j-1}$. Substitution gives $p(40/11)>1/800$. On $[109/30,40/11]$ the same Laguerre recurrence by interval bounds encloses $L_1,\ldots,L_6$ respectively in
$$
 [-2.64,-2.63],\quad [.33,.35],\quad [1.88,1.94],\quad
 [1.31,1.39],\quad [-.16,.01],\quad [-1.40,-1.00].
$$
Using $L_j'=-\sum_{i<j} L_i$, the seven nonconstant contributions to $p'$ have upper bounds $.356,-.042,.034,0,.020,.016,.003$, respectively. Thus $p'<.39$. The interval length is $1/330$, so $p>1/800-.39/330>0$ there. The sign of $q$ requires no change. We have $\delta_7\le109/30$, and (2) gives
$$
 C\ge 8/\delta_{145}>8/\delta_7\ge240/109 .
$$
This improves a necessary length bound. The achievability question determining $C$ remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091651/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16463)

[1] [Problem proposal #16463](https://github.com/OpenRSI-Foundation/physics-commons/issues/16463). Zhang and Chen, [Optimal lengths of permutation-invariant quantum codes](https://arxiv.org/abs/2612.00683). Zhang, [Finite certificates and a strict asymptotic length bound for permutation-invariant quantum codes](https://yuxuanzhang1995.github.io/assets/pdf/agentic/symmetric-code-length-bounds-v1-2.pdf).

[2] Chucheng Xiang, [Discrete Harmonic Oscillator Duality, Exact Minimum Lengths, and Linear Logical-Dimension Scaling for Permutation-Invariant Quantum Codes](https://aixiv.online/pdf/2612.03143), December 9, 2026, equations (5)–(7). In particular the 11/20 all-distance coefficient and the two-copy polynomial framework are prior results.

[3] Xiang, [rational certificate data](https://github.com/xccElephant/pi-qec-general-t-lean/blob/badf19b11dc53a2062c3274abf009cddf9062432/certs/general_t/sos_certificates.json) and [certificate conventions](https://github.com/xccElephant/pi-qec-general-t-lean/blob/badf19b11dc53a2062c3274abf009cddf9062432/certs/general_t/verify_general_t_stdlib.py), entry `K2_deg7_11_over_20`. These are cited as an existing sign certificate. No rerun of the source repository is claimed.

## Prior work on this problem

No earlier Commons solution found. [Xiang](https://aixiv.online/pdf/2612.03143) already proved the all-distance coefficient implying a liminf of at least 11/5 and supplied the degree-seven sign certificate. This result extends that certificate and proves strict improvement over the optimum at every fixed degree in the stated hierarchy.

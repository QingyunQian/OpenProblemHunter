# Quartic overlap and tangent replacement for three maximally entangled states

**Theorem.** For [PC-90312](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889) let $U_i$ be three unitary matrices of order $d$ with $\operatorname{tr} U_i^*U_j=d\delta_{ij}$. Set $T_{ij}=U_i^*U_j$. Write $m$ for the dimension of the real span of the Hermitian real and imaginary parts of $T_{ij}$ for $i<j$. On one copy of the corresponding states $(I\otimes U_i)|\Phi_d\rangle$, two classical messages $A\to B\to A$ suffice for exact discrimination without shared auxiliary entanglement if

* $d\ge70$ for arbitrary triples, or
* $d\ge66$ when $m\le5$.

Alice uses at most $d^2$ initial effects of rank four. The unrestricted range $5\le d\le69$ and two messages at $d=4$ remain open in this argument. The lower cutoffs of 44 and 42 for $m\le4$ and $m\le3$ from [#5533](https://github.com/OpenRSI-Foundation/physics-commons/issues/5533) still apply.

I use the pair-supported Gram protocol of [Zhang and Cui, #3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127), the tangent method in [#3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997) and [#5192](https://github.com/OpenRSI-Foundation/physics-commons/issues/5192), and the spread cancellation idea in #5533. The two cutoffs improve 75 and 73 there. The new objective squares each vertex overlap operator. A comparison of two positive compressions with equal trace controls its extra curvature term.

## 1. A necessary condition for failure

Throughout $r=4$. For an isometry $X:\mathbb C^r\to\mathbb C^d$ put $C_{ij}=X^*T_{ij}X$. Write $C_i=[C_{ij}]_{j\ne i}$ as a horizontal block row, and put

$$
 S_i=C_i C_i^*,\qquad l_i=\operatorname{tr}S_i,\qquad L=\sum_i l_i,\qquad F=\sum_i\operatorname{tr} S_i^2.
$$

All sums over distinct ordered pairs include both orientations. The Gram matrix $Z=(C_{ij})$ includes the diagonal identities. We seek a decomposition of $Z$ into three positive semidefinite matrices supported on the respective block pairs. Their sum cone is closed, since bounded total trace bounds the norm of each positive summand.

Failure gives a separating Hermitian $Y$ with every principal block pair positive semidefinite, $\operatorname{tr}Y=1$ and $\langle Y,Z\rangle<0$. Indeed a nonzero such separator has positive trace by pair positivity. Write $A_i=Y_{ii}$ and $t_i=\operatorname{tr} A_i$. Factoring each positive pair as a Gram matrix gives $Y_{ij}=A_i^{1/2}K_{ij}A_j^{1/2}$ for a contraction. By Hilbert–Schmidt and scalar Cauchy–Schwarz,

$$
 1<\sum_{i\ne j}\sqrt{t_j\operatorname{tr}(A_i C_{ij} C_{ij}^*)}
 \le \sum_i\sqrt{(1-t_i)t_i\,\lambda_{\max}(S_i)}
 \le\sqrt{\tfrac23\sum_i\lambda_{\max}(S_i)} .
$$

Here $\sum t_i^2\ge1/3$. Bound each largest eigenvalue squared from below by its tangent at $1/2$, and every other eigenvalue squared at $0<w<1/2$. Failure forces

$$
 F\ge \tfrac34+2w(L-\tfrac32)-9w^2 . \tag{1}
$$

## 2. The complete horizontal second variation

Adjoin an arbitrary traceless Hermitian separator $H_0$ to the relative tests defining $m$ and let $B_j$ be a basis of their real span. There are at most $p$ tests, where $p=7$ in general or $p=6$ in the second case. On the compact Stiefel manifold minimize

$$
 F+aL+b\sum_j\ell_j^2,\qquad \ell_j=\operatorname{tr} X^* B_j X,\qquad b>0,
$$

with $a>0$ specified below. Along a subsequence as $b\to\infty$ the minimizers converge to a balanced isometry with every $\ell_j=0$. To see this, a balanced competitor exists by [#5533, Lemma 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/5533) since $p<2r$ and $d\ge r(1+\lfloor p/2\rfloor)$. For completeness, minimize just the penalty sum. If positive, $B=\sum\ell_j B_j$ has positive trace on the selected subspace and negative trace on its complement, and commutes with the projection by stationarity. Denote the smallest and largest eigenvalues inside by $u,v$ and the smallest outside by $z$. Keeping a fixed exterior eigenvector for $z$, there is a unit interior partner annihilating the first derivatives of the tests by $2r>p$. Rotating between them yields $u\le z$ by minimality. Holding an interior eigenvector for $v$ fixed instead shows at most $k=\lfloor p/2\rfloor$ exterior eigenvalues are below $v$, since otherwise a real tangent direction strictly decreases the penalty at second order. Thus $0>kz+(d-r-k)v$ while $0<u+(r-1)v$, impossible in the stated dimensions. Comparing the original objective to this balanced competitor proves convergence of the tests to zero. In particular $\operatorname{tr} C_{ij}\to0$ for $i\ne j$.

Put $D=d-r$. Work at each finite penalty, with horizontal perturbations $N$ satisfying $X^* N=0$. The real subspace on which every test derivative vanishes has codimension at most $p$. Along $(X+tN)(I+t^2 N^*N)^{-1/2}$ the off-diagonal compressions have coefficients

$$
 E_{ij}=N^*T_{ij}X+X^*T_{ij}N,\qquad
 J_{ij}=N^*T_{ij}N-\tfrac12\{N^*N,C_{ij}\},
$$

at orders one and two, where braces denote the anticommutator. With $E_i$ the corresponding block row define

$$
 \begin{aligned}
 P(N)&=\sum_i\left(\|E_i C_i^*+C_i E_i^*\|_F^2+
 2\operatorname{tr} S_i E_i E_i^*+a\|E_i\|_F^2\right),\\
 A_{ij}'&=S_i C_{ij}+C_{ij}S_j+aC_{ij},\\
 G(N)&=2\Re\sum_{i\ne j}\operatorname{tr}(A_{ij}')^* N^*T_{ij}N .
 \end{aligned}
$$

Here $\|\cdot\|_F$ is Frobenius norm. Expanding the objective gives the following quadratic form, nonnegative on the test tangent subspace.

$$
 Q(N)=P(N)+G(N)+\operatorname{tr}(W NN^*)-\operatorname{tr}(H N^*N),
 \quad W=2b\sum_j\ell_j B_j .
$$

Indeed the contribution linear in $J$ is $2\Re\sum\operatorname{tr}(A_{ij}')^* J_{ij}$, using both orientations. For Hermitian $M$ define $H$ by

$$
 \operatorname{tr}(HM)=\operatorname{tr}(X^*WX M)
 +\Re\sum_{i\ne j}\operatorname{tr}(A_{ij}')^*\{M,C_{ij}\}.
$$

The omitted nonnegative penalty on first derivatives vanishes on the test tangent subspace. In particular

$$
 \omega=\operatorname{tr}(X^*WX)=2b\sum\ell_j^2\ge0,\qquad
 \operatorname{tr} H=U+\omega,\qquad U=4F+2aL .
$$

## 3. Replacing one lost direction

For a unit exterior vector $y$ there is a unit $v\in\mathbb C^r$ such that $N=yv^*$ is test tangent, since $2r>p$. Write $b_{ij}=X^*T_{ij}y$ and $f_{ij}=(I-vv^*)b_{ij}$. Tangency makes every off-diagonal $\operatorname{tr} E_{ij}=0$, so the component along $vv^*$ cancels and

$$
 E_{ij}=v f_{ji}^*+f_{ij}v^*,\quad x_{ij}=\|f_{ij}\|^2\le1,\quad
 E_i E_i^*=u_i vv^*+\sum_{j\ne i} f_{ij} f_{ij}^* ,
$$

where $u_i=\sum_{j\ne i}x_{ji}$ and $w_i=\sum_{j\ne i}x_{ij}$. For the complementary pair $j,k$ set $s_i=\|C_{jk}\|_{\rm op}$. The sum of squared projections of $U_i y$ onto the ranges of $U_j X,U_k X$ is at most $1+s_i$ by their two-block Gram matrix. Hence $u_i\le1+s_i$. Also $\sum s_i^2\le L/2$ and $\sum s_i\le s=\sqrt{3L/2}$.

To bound $\sum_i(u_i^2+w_i^2)$ we may increase the two entries of each column within $[0,1]$ until $u_i=1+s_i$. The column sums of the entry deficits $1-x_{ij}$ are now $1-s_i$. The row deficit squares sum to at most twice the sum of all entry deficit squares, hence at most $2\sum_i(1-s_i)^2$. Expanding the row sums squared gives $\sum w_i^2\le6+2\sum s_i^2$. Thus

$$
 \sum_i\operatorname{tr}\big((E_i E_i^*)^2\big)\le \sum_i(u_i^2+w_i^2)\le9+2s+3L/2.
$$

The two terms involving $C_i$ in $P$ are bounded together by $6\|S_i\|_F\|E_i E_i^*\|_F$, by Cauchy–Schwarz applied to the two Gram matrices on each side. Therefore

$$
 P(yv^*)\le V=6\sqrt{F(9+2s+3L/2)}+2a(3+s). \tag{2}
$$

Now take **any** horizontal $N$ of Frobenius norm one. Diagonalize $NN^*=\sum_l p_l y_l y_l^*$ and replace each exterior eigenvector of positive weight by a tangent $N_l=y_l v_l^*$ as above. These replacements preserve the row term in $W$ after averaging. For any unitary $T$ put

$$
 \Delta(T)=\sum_l p_l N_l^* T N_l-N^* T N .
$$

For each spectral projection $J$ of $T$ the two terms of $\Delta(J)$ are positive of the same trace $\tau_J=\operatorname{tr}(J NN^*)$. The difference has operator norm at most $\tau_J$ and Frobenius norm at most $\sqrt2\tau_J$ by positivity of the cross trace. Summing with the unit phases, $\|\Delta(T)\|_{\rm op}\le1$ and $\|\Delta(T)\|_F\le\sqrt2$.

This controls the potentially indefinite second-order term. Writing $\Delta_i$ for the row of the two off-diagonal differences, $\|\Delta_i\|_{\rm op}\le\sqrt2$. Nuclear norm duality gives $|\langle S_i C_i,\Delta_i\rangle|\le\sqrt2\operatorname{tr} S_i^{3/2}$. The terms in $C_{ij} S_j$ give the same bound by adjunction. Since $\sum \operatorname{tr} S_i^{3/2}\le\sqrt{FL}$, and the six squared Frobenius differences sum to at most 12,

$$
 \sum_l p_l G(N_l)-G(N)\le J_0=4\sqrt{2FL}+2a\sqrt{12L}. \tag{3}
$$

Use $\sum p_l Q(N_l)\ge0$ and $P(N)\ge0$. With $\operatorname{spr}$ denoting largest minus smallest eigenvalue, we have on **all** unit horizontal directions

$$
 -Q(N)\le \Lambda=\operatorname{spr}(H)+V+J_0 . \tag{4}
$$

## 4. The column trace

Choose any orthonormal exterior basis $y$. Define the Hermitian column matrix $R$ by the sum over $y$ of the average of $P+G$ on $yv^*$ and $iyv^*$, as a quadratic form in $v$. Averaging kills the pure bilinear terms. The $G$ part is $o(1)$ in norm along the balanced limit because $\sum_y y^*T_{ij}y=-\operatorname{tr} C_{ij}$. We claim

$$
 \begin{aligned}
 \operatorname{tr}R&\le T_0+o(1),\qquad
 T_0=14rL+2r\sqrt{FL/2}-4rF-L^2+a(12r^2-2rL),\\
 R&\succeq [2(2L-F)+2a(6r-L)]I+o(1),\\
 \operatorname{spr}R&\le B+o(1),\qquad B=T_0-r[2(2L-F)+2a(6r-L)] .
 \end{aligned} \tag{5}
$$

Here are details for the trace. Without a tangency restriction $E_{ij}=v b_{ji}^*+ b_{ij}v^*$. Phase averaging gives $E_i E_i^*$ averaged as $\sum_j(\|b_{ji}\|^2 vv^*+\|v\|^2 b_{ij}b_{ij}^*)$. Using $\sum_y b_{ij}b_{ij}^*=I-C_{ij}C_{ij}^*$, the last two terms of $P$ yield the matrix lower bound in (5), since the omitted $vv^*$ contribution from the $S_i$ term is nonnegative. Their joint trace is

$$
 2\sum_i [(2r-l_i)l_i+r(2l_i-\operatorname{tr} S_i^2)]+2ar(6r-L).
$$

For the first term, put $k_i=\sum_{j\ne i} C_{ij}b_{ji}$. The phase average of the square is $2\|k_i v^*+\sum_{j\ne i} b_{ij}v^* C_{ij}^*\|_F^2$. In the trace over an orthonormal column basis the cross terms are $o(1)$ because they contain $\operatorname{tr} C_{ij}^*$. Furthermore

$$
 \sum_{i,y}\|k_i\|^2=L-F+\sum_{i,j,k\ {\rm distinct}}\operatorname{tr} C_{ij} C_{jk} C_{ki}
 \le L-F+\sqrt{FL/2}.
$$

Indeed $\sum_y b_{ji}b_{ki}^*=C_{jk}-C_{ji} C_{ik}$. The sum of $\|C_{ij}C_{jk}\|_F^2$ over distinct indices is at most $F/2$, because at each middle vertex it is twice the cross trace of two positive summands of $S_j$, bounded by half the trace of their sum squared. Apply Cauchy–Schwarz to the cyclic sum.

For the other squared term set $g_{jk}=\operatorname{tr} C_{ik}^* C_{ij}$ at fixed $i$. Summing over $v,y$ gives

$$
 \sum_{j,k\ne i}g_{jk}\left(\operatorname{tr} X^* T_{ik} T_{ij}^* X-\overline{g_{jk}}\right)
 \le 2r l_i-l_i^2/2 .
$$

The unitary product trace has modulus at most $r$, $\sum|g_{jk}|\le2l_i$ and the two diagonal squares alone sum to at least $l_i^2/2$. Adding the contributions with their factors of two and using $3\sum l_i^2\ge L^2$ proves (5).

## 5. Eliminating the multipliers

The phase sum of $-Q$ gives the column matrix $M=D H+\omega I-R$ because the exterior trace of $W$ is $-\omega$. For every complex column subspace with projector $\Pi$, $2\operatorname{tr}(\Pi M)$ is the real trace of $-Q$ on horizontal matrices $N=N\Pi$. Intersect this real space with the test tangent space and complete an orthonormal basis. At most $p$ directions are lost, each costing at most (4), so $\operatorname{tr} M_+\le p\Lambda/2$ by choosing the positive spectral space.

Write $\beta=\operatorname{tr} M=D U+d\omega-\operatorname{tr} R$. Since $\operatorname{spr}M\le 2\operatorname{tr} M_+-\beta$, we have

$$
 \beta\le p\Lambda/2,\qquad (D-p)\Lambda\le D(V+J_0)+B-\beta+o(1).
$$

These inequalities hold before passing to the limit. Eliminating $\Lambda$, dropping $d\omega\ge0$ and taking the balanced limit gives

$$
 DU\le T_0+c(V+J_0+B/D),\qquad c=\frac{pD}{2D-p}. \tag{6}
$$

In particular the row count on the left is $d-r$. All errors in (5) involve bounded compressions at fixed $d$ and vanishing off-diagonal traces. No bound on the penalty multipliers has been assumed.

## 6. Exact certificate and LOCC

For $(p,d,a)=(7,70,203/500)$ or $(6,66,199/500)$, inequality (6) contradicts (1). The following instructions specify the full rational check in [cutoffs.py](cutoffs.py). Upper bound each square root $\sqrt{xy}$ by $(t x+y/t)/2$ with the following choices.

| $x$ | $y$ | $t$ |
|---|---|---|
| $F$ | $L/2$ | $11/10$ |
| $1$ | $3L/2$ | $168/100$ |
| $F$ | $9+2s+3L/2$ | $443/100$ |
| $1$ | $12L$ | $473/100$ |

Use the bound on $s$ in the third row and $\sqrt{2FL}=2\sqrt{FL/2}$. The right side of (6) minus its left side now has negative coefficient of $F$. Insert (1) at $w=42/1000$. The two concave quadratics in $L$ have maxima below $-1.75$ and $-2.30$ respectively by exact evaluation at their vertices. For larger $d$ the original right side is nonincreasing at fixed $F,L$, since $B\ge0$ by (5) in the limit, and the left side is nondecreasing. Therefore the limiting balanced isometry always has the required pair decomposition.

For each traceless $H_0$ there is such a frame with $\operatorname{tr}H_0 XX^*=0$. Take all balanced frames for the relative tests that have a pair decomposition. They form a compact set. The convex hull of their $XX^*/r$ contains $I/d$ by strict separation. Carathéodory gives a mixture with at most $d^2$ frames and weights $p_a$. Alice uses Kraus operators $\sqrt{dp_a/r}\, X_a^{\mathsf T}$ and sends the outcome. For that frame write $W_0=[U_1X,U_2X,U_3X]$. For each positive pair summand $R_e$ of $W_0^* W_0$ Bob uses effect $(W_0^+)^*R_e W_0^+$ with the unused orthogonal complement as a null outcome. These effects sum to identity after adding the complement. Their compressions are $R_e$ since each summand annihilates the kernel of $W_0$.

Each pair outcome leaves at most two pure states, with matrices $V_i,V_j$ obtained by applying the square root of the effect to $U_iX,U_jX$. Their cross trace vanishes since the off-diagonal block of the unique pair containing both indices is $C_{ij}$. A traceless matrix $V_jV_i^*$ has a zero-diagonal orthonormal basis by numerical range convexity and induction on the orthogonal complement. Bob measures in that basis and sends both local outcomes together. Alice's remaining vectors are orthogonal and she reads the label. This gives the asserted finite protocol.

The separate [matrix diagnostic](matrixcheck.py) tests the second variation by direct retraction, including a negative control omitting $G$. Only the algebraic proof and the rational certificate enter the dimension guarantee.

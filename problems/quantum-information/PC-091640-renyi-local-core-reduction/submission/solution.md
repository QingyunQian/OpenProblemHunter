# PC-91640 · Reducing singular Rényi minima and adjoining arbitrary row and column multiplicities

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can weakly entangling two locally optimal inputs reduce output Rényi entropy strictly above order one half?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/)

**Partial result**

For 1/2 < α < 1 the assertion is invariant under arbitrary full rectangular matrix amplification with a rank-one auxiliary input. It is also equivalent to the assertion on computable subspaces obtained by closing the zero-curvature directions under projected ternary products. A transverse growth estimate extends the criterion even to incomplete copy spaces. Both factors can have copies on both sides as well as singular, noncopy directions of zero curvature.

Soga [2] treated no common copy or a shared fixed side of support. Cao [3] treated a one-sided copy condition on every regular zero direction in one factor. Neither hypothesis holds for the pair in §5. The reduction uses the moving estimate of [2] and curvature comparisons of [1]. Earlier review #16454 discussed the formulation and prior work.

Put $p=2\alpha\in(1,2)$, $F(A)=\operatorname{Tr}|A|^p$, with $\|\cdot\|$ denoting the Hilbert–Schmidt norm. Local minimality at a unit $X$ with $q=F(X)$ means precisely
$$
 F(A)\ge q\|A\|^p
$$
in a neighborhood of $X$ inside the space in question. We give two operations preserving the answer **in both directions**. They can be iterated. The first also works for $0<p<2$. The second uses $1<p<2$ throughout.

## 1. Adding a rectangular factor

For a matrix space $U$ and unit $X\in U$, replace them by
$$
 M_{a,b}\otimes U,\qquad E_{00}\otimes X.
$$
Here $a,b\ge1$ are arbitrary, and the auxiliary indices start at zero. This preserves local minimality in both directions.

Indeed, for any block matrix $T=[T_{ij}]$,
$$
 F(T)^{2/p}\ge\sum_{ij} F(T_{ij})^{2/p}. \tag{1}
$$
To see this, $G(H)=(\operatorname{Tr} H^{p/2})^{2/p}$ is superadditive on positive semidefinite matrices. Normalize two nonzero summands by their respective $G$ values and apply trace concavity to the convex combination with weights proportional to those values. Trace concavity follows by scalar Jensen in an eigenbasis of the mixture. Apply superadditivity first to $T^*T$ written as a sum of row-strip Gram matrices, then to each row strip times its adjoint.

Apply unitaries on the auxiliary row and column spaces taking the distinguished basis vectors to uniform vectors. At the new base every block is $X/\sqrt{ab}$. In a sufficiently small neighborhood every block individually satisfies the homogeneous inequality in $U$. Equation (1) gives the inequality for $T$ by summing the squared Hilbert–Schmidt norms. Restriction to a single block proves necessity. In particular the conclusion applies to $U=K_1\otimes K_2$, so **either or both factors** can be amplified, independently and on both sides. A permutation of the tensor indices is understood.

## 2. Removing transverse directions

Let $X\in C$, $Y\in L$ be unit inputs in complex matrix spaces. Write $q=F(X)$ and $r=F(Y)$. Assume that $X\otimes Y$ is locally minimizing in $C\otimes L$, so each individual input is locally minimizing there in its own space. Consider a subspace $E\perp C$. In singular bases of $X$ let $\Delta_X H$ denote the block from the null column space to the null row space. Use the regular quadratic form of [1,2] on $\ker\Delta_X$,
$$
 b_X(H)=\sum_{ij}\left(g(s_i,s_j)|H_{ij}|^2-
 e(s_i,s_j)\operatorname{Re}(H_{ij}H_{ji})\right)-q\|H\|^2, \tag{2}
$$
with zero padding to square size, omitting double zeros. Here
$$
 g(s,t)=\frac{s^p-t^p}{s^2-t^2},\qquad
 e(s,t)=\frac{s t^{p-1}-t s^{p-1}}{s^2-t^2}
$$
use continuous values away from the double zero. In particular $g(s,0)=s^{p-2}$, $e(s,0)=0$. On orthogonal directions this is the normalized second variation up to the factor $p/2$ in the quadratic coefficient.

Write $J(T)$ for the matrix obtained by replacing singular values by their $(p-1)$st powers. Suppose
$$
 \begin{split}
 &J(A)\perp E\otimes L\quad\text{for all }A\in C\otimes L, \tag{3}\\
 &b_X(H)>0\quad(0\ne H\in E,\ \Delta_X H=0). \tag{4}
 \end{split}
$$
Then the product is locally minimizing in $(C\oplus E)\otimes L$. In fact for some $\eta>0$ near the product, writing $Z=A+R$ in the orthogonal splitting,
$$
 F(Z)\ge qr\|Z\|^p+\eta\|R\|^2. \tag{5}
$$
The reverse implication on local minimality follows by restriction. The forward assertion works even if the actual first space $K$ merely satisfies $X\in K\subseteq C\oplus E$. In particular, auxiliary corner blocks used to build $C$ need not belong to $K$.

**Proof of strict transverse curvature.** Set $P=X\otimes Y$, $E_0=E\cap\ker\Delta_X$ and $W=L\cap Y^\perp\cap\ker\Delta_Y$. For $H\in E\otimes L$ with $\Delta_P H=0$, projection onto both null spaces of either individual factor vanishes, since they lie inside the product null spaces after extending by the entire other factor. Taking slices gives
$$
 H=D\otimes Y+M,\qquad D\in E_0,\quad M\in E_0\otimes W .
$$
There are no cross terms between these two pieces in (2) for $P$. Indeed, each weighted cross term with a simple tensor of second component $B\in W$ contains $\sum_k t_k^{p-1}B_{kk}$ or its conjugate, for singular values $t_k$ of $Y$. This follows from homogeneity of $g,e$ of degree $p-2$. The sum vanishes since stationarity on the complex space $L$ gives $\langle J(Y),B\rangle=r\langle Y,B\rangle$. Thus
$$
 b_P(H)=r b_X(D)+b_P(M). \tag{6}
$$

For clarity the tensor estimate from [1,2] needed for the second term uses just the restrictions of (2) to $E_0,W$. In orthonormal coordinates write them as $v^*D_i v-\operatorname{Re}v^T Z_i v$, respectively, where $D_i$ is Hermitian and $Z_i$ symmetric. By (4) and local minimality at $Y$ they are nonnegative for every phase. Hence $|v^T Z_i v|\le v^*D_i v$, and $D_1$ is positive definite on $E_0$ by averaging the values at $v,iv$. The scalar coefficient comparison of [1, Lemma 6, (29), (43)] gives for the coefficient vector $m$ of $M$
$$
 b_P(M)\ge m^*(D_1\otimes D_2+rD_1\otimes I+qI\otimes D_2)m
 -\operatorname{Re}m^T(Z_1\otimes Z_2)m .
$$
In applying it, the two scalar inequalities are $g(su,tv)\mp e(su,tv)\ge g(s,t)g(u,v)\mp e(s,t)e(u,v)$ on the Hermitian and skew-Hermitian components. Single zero endpoints follow by continuity. Double zero product entries vanish by $\Delta_P M=0$. The last symmetric contraction has absolute value at most $m^*(D_1\otimes D_2)m$ by [1, Lemma 7], equivalently by rescaling each $Z_i$ by $(D_i+\epsilon I)^{-1/2}$ on the right and its transpose on the left, applying the Takagi norm bound and letting $\epsilon\downarrow0$. This leaves at least $r m^*(D_1\otimes I)m$. Together with (6) this proves $b_P(H)>0$ for every nonzero regular transverse $H$. This step requires no assertion about curvature along $C$ beyond local minimality at $Y$.

**Proof of (5).** If it fails, take $A_n\to P$ and nonzero $R_n\to0$ with the quotient $(F(A_n+R_n)-qr\|A_n+R_n\|^p)/\|R_n\|^2<1/n$. Pass to a subsequence with $R_n/\|R_n\|\to H$. Since $DF(A_n)[R_n]=p\operatorname{Re}\langle J(A_n),R_n\rangle=0$ by (3), the moving-base lemma of [2, §1] bounds the lower limit of
$$
 \frac{F(A_n+R_n)-F(A_n)}{\|R_n\|^2}
$$
by $+\infty$ if $\Delta_P H\ne0$, and from below by $(p/2)(qr+b_P(H))$ otherwise. This estimate allows arbitrary relative rates of $A_n-P$ and $R_n$. Briefly, in the Hermitian dilation replace the second derivative of $|x|^p$ by its truncation at height $N$, integrating twice from zero. The discarded part is convex, so its trace lies above its tangent. The smooth trace Hessian of the retained part has coefficients given by divided differences of the first derivative. Taking the sequence limit first and then $N\to\infty$ gives (2) plus the norm term, and the null-null compression contributes $(N/2)\|\Delta_P H\|^2$ before the final limit. See [2] for the full argument.

On the other hand $F(A_n)\ge qr\|A_n\|^p$ and $\|A_n+R_n\|^2=\|A_n\|^2+\|R_n\|^2$. The upper limit is therefore at most $(p/2)qr$, a contradiction.

## 3. A finite reduction intrinsic to one input

Let $\mathcal T(C)$ be the smallest complex space containing $C$ closed under $A B^* D$ with all three arguments in the space. It can be constructed by adjoining the products of basis elements and taking spans until the dimension stops growing. If $E\perp\mathcal T(C)$ then (3) holds for **every** second space. Indeed $J(A)=A h(A^*A)$ for a polynomial $h$ interpolating $x^{(p-2)/2}$ at the positive eigenvalues of $A^*A$. No constraint is needed at zero. Its expansion has all first factors in $\mathcal T(C)$.

Now start with any normalized local minimum $X$ in $K$. Let $C_0$ be the complex span of $X$ and all $H\in K\cap X^\perp\cap\ker\Delta_X$ with $b_X(H)=0$. The latter set is the real kernel of a positive semidefinite quadratic form. Iterate
$$
 C_{j+1}=\operatorname{proj}_K\mathcal T(C_j).
$$
The spaces are increasing inside $K$, hence stabilize in finite dimension at some $C$. Then $E=K\ominus C$ is orthogonal to $\mathcal T(C)$, and (4) holds by construction and regular nonnegativity in $K$. Thus the answer for $(K,L)$ is **equivalent** to the answer for $(C,L)$ for any second local minimum. The same reduction can be applied in the other factor. This is a finite linear-algebra reduction given the form coefficients, without any order-of-vanishing test on the flat directions. It need not decrease dimension.

## 4. The two-sided copy case

For example let $C=M_{a,b}\otimes S$ with $S$ unit and $X=E_{00}\otimes S$, allowing zero padding. Then local additivity on $C$ with every partner follows from §1, starting with the one-dimensional span of $S$. In (3) it suffices that every grid block of every $H\in E$ be orthogonal to $J(S)$ since, after permutation, $A=S\otimes B$ and $J(A)=J(S)\otimes J(B)$.

When $C\subseteq K$ and $X$ is locally minimizing in $K$, this block condition for $E=K\ominus C$ is automatic. Indeed every nearby unit rank-one grid coefficient times $S$ has the same value and is itself locally minimizing. Stationarity there, paired with $E$, gives the required orthogonality against that coefficient times $J(S)$. Such coefficients span the full grid by independently perturbing the two unit vectors and taking differences after rescaling. Thus if the regular zero directions all lie in this full grid, (4) suffices with no restriction on the partner. This includes the one-sided setting of [3] when one grid dimension is one and permits both dimensions to exceed one.

## 5. A pair with additional flat directions outside both copy spans

Take $p=3/2$. Use one-based indices inside the following matrices and zero-based auxiliary grid indices. Set
$$
 S=(E_{11}+E_{22})/\sqrt2,\qquad B=(E_{13}+E_{31})/\sqrt2
$$
in size three. This is the equal-weight example in [2, §4] after a basis rotation. On the normalized line through $S+zB$ the two largest singular values are $1/\sqrt2+O(|z|^2)$ and the smallest is asymptotic to $|z|^2/\sqrt2$ by the determinant. The sum of the squares of the two large values differs from one by $O(|z|^4)$, so their contribution to $F$ changes by $O(|z|^4)$ by Taylor expansion about equal squared values. The small value contributes a positive term of order $|z|^3$. This proves projective strictness with zero regular curvature. There is no copy on either side since $B$ has both off-diagonal support blocks.

Take $4$ and $1$ on the diagonal of a $3$-by-$2$ matrix and divide by $\sqrt{17}$ to form $D$. Define $T=E_{12}+E_{21}$ and $R=E_{32}+T/4$ in the same shape. Write $U=D\otimes\operatorname{span}\{S,B\}$, which inherits the preceding projective strictness. Put
$$
 C=M_2\otimes U,\qquad X=E_{00}\otimes D\otimes S,\qquad
 E=\operatorname{span}\{E_{00}\otimes R\otimes S,\ E_{11}\otimes T\otimes S\}.
$$
Every ternary word in $C$ has diagonal middle factor, giving $E\perp\mathcal T(C)$. The second generator of $E$ lies entirely in the null-null block, and the first has zero null-null block. For the first generator (2) is $F(S)b_D(R)$, and the least value over phases occurs at a real coefficient since $e\ge0$. In units of $17^{1/4}$ the least $b_D$ over phases of $R$ is
$$
 \left(1-\frac9{17}\right)+
 \frac{2}{16}\left(\frac13-\frac9{17}\right)=\frac{91}{204}>0 .
$$
Here the row-three entry gives the first difference, the symmetric pair gives the second using $g-e=(s^{p-1}-t^{p-1})/(s-t)$, and $F(D)/17^{1/4}=9/17$. Thus (4) holds. In contrast a common block space freely adjoining $T\otimes S$ to $U$ would fail individual local minimality by the negative second difference.

By [2, Theorem 1], $U$ pairs locally with every other local minimum. By §§1–2 so does $C\oplus E$. Individual local minimality follows by taking a scalar partner first. The same therefore holds on the smaller space
$$
 K=E_{00}\otimes U+
 \operatorname{span}\{E_{10}\otimes D\otimes S,\ E_{01}\otimes D\otimes S\}+E
$$
which lacks the $E_{11}\otimes D\otimes S$ corner. Use **two copies of this $K$** in the question. Both have both copy types and varying row and column support. Each has the additional flat direction $E_{00}\otimes D\otimes B$. This lies outside the combined left and right copy spans, since a pure support-to-null or null-to-support matrix in $K$ must have zero coefficient on $B$ by inspecting its distinct last-factor entries. Neither previous test [2,3] applies directly to this pair. The proof is local for all joint perturbations and uses no assumption of analyticity of the full singular objective.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993)

[1] Yang and Gour, [The One Half Threshold for Local Additivity of Rényi Output Entropy](https://arxiv.org/pdf/2612.06433v1), especially Lemmas 6–7, the comparisons in (29) and (43), and §VI on singular inputs.

[2] Yohtaro Soga, [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), [pinned materials](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640), especially the moving-base lemma, the no-common-copy theorem and the example of §4.

[3] 曹皓玮, [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187), [pinned materials](https://github.com/gitchw/physics-commons-contributions/tree/3e41f18ffa8320c6cca44838c3546a330c539938/pc91640), one-sided copy curvature condition and growth estimate.

[4] Xiaotian Li, [original proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993), and [formulation review #16454](https://github.com/OpenRSI-Foundation/physics-commons/issues/16454).

## Prior work on this problem

[Soga #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) covers no common copy and provides a moving-base estimate. [Cao #16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187) gives a one-sided curvature criterion. Here both sides can have copies alongside noncopy flat directions. [#16454](https://github.com/OpenRSI-Foundation/physics-commons/issues/16454) is my separate formulation review.

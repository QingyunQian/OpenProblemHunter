# Balanced XYZ products with optimal pure-Pauli distances

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Second construction for [PC-90195](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001).** For every $\epsilon>0$ and all sufficiently large powers of two $S$, there are bounded-weight binary XYZ products with

$$
N=656 S^6,\quad K=16 S^6,\quad D=\Omega_\epsilon(N^{1/2-\epsilon}),
\quad D_X,D_Y,D_Z=\Theta_\epsilon(N^{2/3}).
$$

Here $D_i$ minimizes weight over nontrivial logical operators using only the identity and Pauli $i$. The three check matrices have $(n_i,m_i)=(4,2)S^2,(20,16)S^2,(4,2)S^2$, respectively. In fact, writing $d_i$ for the classical distance of $\ker H_i$,

$$
D_X=d_2d_3,\qquad D_Y=d_1d_3,\qquad D_Z=d_1d_2.
$$

The [first construction](proof.md) paid a logarithmic cost in input distance for spectral separation. Here every auxiliary multiplier has **constant** order throughout the family, every classical input has linear distance, and only mixed-Pauli representatives could give distance $o(N^{2/3})$. The lower bound on unrestricted distance still falls short of the target.

We use Sections 1, 2 and 4 of the [proof](proof.md), including the local polynomial method of [Zhang and Cui](https://github.com/DelicateNorman/pc-90195/blob/0ab93f3e339882b1e52479d2c93bbeeae5ffd73b/submission/proof.md). All spectra used for separating XYZ axes are over $\overline{\mathbb F}_2$. Real eigenvalues enter only in the graph expansion estimate.

## 1. Tanner matrices with a fixed set of eigenvalues

Fix $\tau=1/32$ and a sufficiently large power of two $d$. Put $r=d/4$. We construct a sequence of bipartite binary bit/check adjacencies $G_d(j)$, indexed by $j\ge0$, with the following properties.

* There are $m=d^2 2^j$ checks and $2m$ bits. Each row has weight at most $2d$ on the full symmetric adjacency. The check matrix $H$ has invertible $HH^\mathsf T$.
* The set of eigenvalues equals that at $j=0$, even as the dimension grows.
* For any fixed invertible symmetric binary matrix $R$, the adjacency $G_d(j)\otimes R$ is recoverable in the sense of (2) of the first proof with $s=\Theta_d(m)$ and

$$
h\le 2\log_{\beta_d} m+O_d(1),\qquad
\beta_d=\tau^2\sqrt d/60 .
$$

Only sufficiently large $j$ is needed for this last assertion. The matrix $R$ may also be $[1]$.

### Local constraints and the base graph

There is a binary $r\times d$ matrix $V=[I_r\mid W]$ such that every nonzero vector of its kernel and of its row space has weight greater than $\tau d$. Indeed choose $W$ with independent fair entries. A fixed nonzero candidate word lies in the kernel with probability at most $2^{-r}$, since it must have a nonzero suffix. It lies in the row space with probability at most $2^{-(d-r)}$, since its prefix fixes the coefficients and must be nonzero. There are at most $2^{d H_2(\tau)}$ words of weight at most $\tau d$, where $H_2$ is the binary entropy and $H_2(1/32)<1/4$. A union bound proves existence. Equivalently every set of at most $\tau d$ columns is independent and deleting at most $\tau d$ columns leaves full row rank. Both rank statements persist over $\mathbb F_4$ and after scaling columns by nonzero elements.

Use the simple graph $K_{d,d}$ with one $\mathbb F_4$ bit symbol per edge and $r$ check symbols per vertex. At each vertex permute the columns of $V$ onto its incident edges so that the $r$ systematic edges chosen at each vertex are all distinct across vertices. This is possible by using $r$ disjoint perfect matchings for the left vertices and another $r$ for the right, for example the cyclic shifts. Scale each local column by its own variable $z_{v,e}$, separately at the two ends of each edge. Stack the resulting vertex constraints to form the rectangular matrix $U$.

Consider the full-size minor of $U$ on all chosen systematic edges. The term assigning each such edge to the vertex that chose it has monomial $\prod z_{v,e}$ over those designated incidences, with coefficient the product of the local identity determinants. No other assignment to vertices uses that monomial. In Cauchy–Binet for $\det(UU^\mathsf T)$ its square cannot cancel against another minor, since the variables identify the edges. Each variable has degree at most two. Interpolation on $(\mathbb F_4^\times)^{\{\text{incidences}\}}$ therefore gives nonzero scalings making the Gram matrix invertible. Replace entries by the symmetric two-bit representation of $\mathbb F_4$ in Section 3 of the first proof. This gives the binary base matrix $H$. A check meets at most $d$ symbol positions and a bit at most $2r$ check symbols, so the binary degree bound is $2d$.

### Lifting the graph and the local constraints

Use [Marcus, Spielman and Srivastava, Theorem 5.5 and its proof](https://arxiv.org/pdf/1304.4132#page=9) to choose successive bipartite Ramanujan 2-lifts of $K_{d,d}$. The $j$th graph has $v=2d\,2^j$ vertices and $dv/2$ edges. In a 2-lift each old edge gives a matching on the two pairs of new endpoints. Copy the vertex constraints with exactly their old incidences, column orders and scalings. There are $2rv=d^2 2^j$ binary checks and $dv$ binary bits.

Every lifted binary incidence block acts on the new two-sheet label by either identity or swap. Over $\mathbb F_2$, the line spanned by $(1,1)$ is invariant with trivial action, and the quotient action is also trivial. Consequently the lifted symmetric adjacency is block triangular with two diagonal copies of the old adjacency. Its spectrum as a set stays fixed. The same applies to the lifted check Gram matrix since both the lifted check matrix and its transpose preserve the corresponding sheet filtrations and induce the old maps on each diagonal. Thus every lifted Gram matrix is invertible. This argument permits growing Jordan blocks away from zero.

## 2. Polynomial recovery for arbitrary small binary supports

Write $\Gamma$ for the real adjacency of the lifted $d$-regular graph on $v$ vertices. For any vertex set $X$ of size at most $v/d$, the two trivial eigenspaces together are the span of the indicators of the two sides. The squared norm of the projection of $\mathbf 1_X$ onto that space is at most $2|X|^2/v$. All other eigenvalues have magnitude at most $2\sqrt{d-1}$. Hence

$$
\|\Gamma\mathbf 1_X\|^2\le 4d|X|+2d^2|X|^2/v\le 6d|X|.
$$

The number of internal edges of $X$ is at most $2\sqrt d\,|X|$ by Cauchy–Schwarz. The number of vertices with at least $\tau d/2$ neighbors in $X$ is at most $24|X|/(\tau^2d)$ by the squared-norm bound. For the constants below we use $|X|\le v/(2d)$ in the neighbor estimate, which improves 6 to 5 and 24 to 20.

Let $A=G_d(j)\otimes R$. Suppose the unknown binary vector $z$ is supported on a specified set of at most $s=\lfloor v/d^2\rfloor$ binary coordinates. Group the coordinates by their underlying graph edge or vertex. Let $F$ be the edges with a potentially nonzero bit block and $U$ the vertices with a potentially nonzero check block. Each block includes all multiplier coordinates. Initially $|F|+|U|\le s$. At all later stages the two sets only shrink. The data are $(A+tI)z$, updated as known contributions are removed.

Each round has two steps.

1. At $x\in U$, call an incident edge blocked if it is in $F$ or its other endpoint is in $U$. When at most $\tau d$ edges are blocked, the data on the unblocked edges recover the whole check block at $x$. In those equations the bit unknowns and other endpoint unknowns vanish, and the transpose of the surviving local column matrix is injective. Its binary representation remains injective after tensoring with $R$. Remove all check blocks recovered this way. For the remaining vertices $U'$,

$$
|U'|\le \frac{4|F|}{\tau d}+\frac{20|U|}{\tau^2d}.
$$

Indeed each remaining vertex has more than $\tau d/2$ edges in $F$ or more than $\tau d/2$ neighbors in $U$. The first estimate counts the two ends of each edge, and the second uses $|U|\le v/(2d)$.

2. At every vertex outside $U'$ with at most $\tau d$ remaining incident edges of $F$, its check equations recover those bit blocks by local column independence. Again the multiplier is invertible. If two equations recover the same block, use either one fixed in advance. Remove all recovered edges. The remaining edges $F'$ lie inside

$$
X=U'\cup\{x:\deg_F(x)>\tau d\},\qquad
|X|\le \frac{6|F|}{\tau d}+\frac{20|U|}{\tau^2d}.
$$

For sufficiently large $d$, $|F|+|U|\le v/d^2$ ensures $|X|\le v/d$. Thus $|F'|\le2\sqrt d\,|X|$.

With $W(F,U)=|F|+\sqrt d\,|U|$ these estimates give

$$
W(F',U')\le
\frac{16|F|/\tau+60|U|/\tau^2}{\sqrt d}
\le W(F,U)/\beta_d .
$$

Take $d$ so large that $\beta_d>1$. In at most $1+\lceil\log_{\beta_d}(\sqrt d\,s)\rceil$ rounds the remaining potential is below one. Each of the two recovery steps uses constant matrices, followed by a subtraction involving at most one power of $t$. The choices of sets and recovery maps depend only on the allowed support. The resulting linear recovery has degree less than twice the number of rounds, which proves the promised parameters.

## 3. Constant auxiliary dimensions and three separated spectra

For finite sets of nonzero eigenvalues, Section 4 of the first proof supplies a symmetric invertible binary multiplier $R$ with row weight at most 24 avoiding any finite Frobenius-stable set of forbidden nonzero ratios. Its order $2k$ can be taken a power of two by choosing $k$ a sufficiently large power of two. In this construction all forbidden sets are determined **at the base level**, irrespective of $S$.

Choose fixed powers of two $d_c<d_1<d_f$ sufficiently large that $\beta_{d_c}>1$ and

$$
\frac{2\log(1+48d_c)}{\log\beta_{d_1}}\le\epsilon,\qquad
\frac{2\log(1+48d_1)}{\log\beta_{d_f}}\le\epsilon.
$$

Use four towers from Section 1. Choose levels later. Start with $C=G_{d_c}(j_c)$. Take $A_1=G_{d_1}(j_1)\otimes R_1$ with nonzero spectrum disjoint from $C$, by forbidding all nonzero ratios of an eigenvalue of $C$ to one of $G_{d_1}(0)$. Write $\sigma$ for the spectrum including zero.

Next choose $B=G_{d_f}(j_b)\otimes R_b$ whose nonzero spectrum avoids

$$
\{a+c:a\in\sigma(A_1),\ c\in\sigma(C)\}.
$$

This is achieved by dividing all nonzero members by all nonzero eigenvalues of $G_{d_f}(0)$ to obtain the forbidden ratios. In particular $B$ and $C$ have disjoint nonzero spectra. Put $A_2=C\boxplus B$ with even total check parity for bits. Its spectrum consists of all sums $c+b$. No nonzero $a\in\sigma(A_1)$ equals such a sum, since $b=0$ is excluded by the first separation and $b\ne0$ by the second. Finally take $A_3=G_{d_f}(j_e)\otimes R_e$ avoiding the combined nonzero spectra of $A_1,A_2$ by the same ratio construction. All sets are Frobenius-stable.

For $A_1,C,B,A_3$ the Gram matrices are invertible, hence the zero eigenvalue is semisimple and the kernels lie wholly on bits. For $A_2$, split $C,B$ into kernels and images. On every summand except the tensor of the two kernels the sum is invertible, by disjointness away from zero. Thus zero is semisimple for $A_2$ as well, with $\ker A_2=\ker C\otimes\ker B$ on bits. All three $H_i$ have full row rank.

Each check count before forming the Cartesian sum is $d^2 2^j$ times the multiplier order. Since all these factors are powers of two, for sufficiently large powers of two $S$ choose the levels to give check counts $2S^2,2S,2S,2S^2$ for $A_1,C,B,A_3$, respectively. Each bit count is twice its check count. This gives the stated $(n_i,m_i)$ and the dimension calculation of Section 5 of the first proof.

## 4. Unrestricted and pure distances

Lemma 1 of the first proof applies to $A_1,A_3$. Apply its estimate (3) to whichever of $q_1,q_2$ is nonzero. All auxiliary orders are fixed. A graph with check count $m$ after multiplication has threshold $\Theta_\epsilon(m)$ and recovery height at most $2\log_{\beta_d}m+O_\epsilon(1)$.

* Centering at $A_1$, use $B$ to test $A_2$ and all of $A_3$ for the other test. The numerator is $\Omega_\epsilon(S^3)$ and the denominator is $O_\epsilon(S^{3\epsilon})$ by the degree choices and $\Delta(A_1)\le48d_1$.
* Centering at $C$, test with $A_1,A_3$. The numerator is again $\Omega_\epsilon(S^3)$ and the denominator is $O_\epsilon(S^{4\epsilon})$ since $\Delta(C)\le2d_c$.

This proves $D=\Omega_\epsilon(S^{3-4\epsilon})$, which implies the stated bound since $N=656S^6$.

For each of $A_1,C,B,A_3$ the recovery threshold, evaluated at $t=0$, gives linear distance of its kernel. A nonzero matrix in a tensor product of two codes has at least the first distance in nonzero rows, each of weight at least the second distance, by looking at a nonzero column. A tensor of two minimum words attains the product. Consequently $\ker A_2=\ker C\otimes\ker B$ also has linear distance in its bit count. All $d_i$ are $\Theta_\epsilon(S^2)$.

A pure Pauli of direction $i$ has $x_i=0$ and $x_j=x_k=y$. It commutes exactly when $(A_j+A_k)y=0$. Pairwise spectral separation and semisimple zero give

$$
\ker(A_j+A_k)\ \text{on the pair}\ =\ker A_j\otimes\ker A_k .
$$

Thus every nonzero slice at fixed coordinate of axis $i$ weighs at least $d_jd_k$. Conversely, take a bit unit $e_i\notin\operatorname{im} A_i$ and minimum bit words $b_j,b_k$ of the two kernels. Set $y=e_i\otimes b_j\otimes b_k$ in the indicated axes. The projection $q_j$ is nonzero because on the $\ker A_k$ summand of axes $i,k$ the quotient is by the image of $A_i$. Hence this is a nontrivial logical operator of weight $d_jd_k$, proving all three equalities. The argument for mixed Pauli errors uses the weaker estimate (3), so these equalities do not give a full solution to PC-90195.

## 5. A limitation of the ball estimate

The following is an upper bound on **what formula (3) can certify**, with no implication of an upper bound on the actual distance. It explains why choosing several different recovery speeds for the same graph cannot on its own resolve the remaining question.

Let $n$ be the maximum of the three adjacency orders. Assume binary simple graph adjacencies of degree at most $w$ and any two applications of (3) centered in different directions. Each may choose its own Cartesian decomposition, support thresholds and recovery heights, including different parameters for the third axis. If the weaker of the two right sides of (3) is $L$, then

$$
L\le n^{\,1+1/(2(1+\kappa))},\qquad
\kappa=\frac{\log 2}{\log(1+w)}.
$$

In particular for balanced inputs the exponent in $N$ is at most $1/2-\kappa/(6(1+\kappa))$. This holds for every choice of the two applications, so one may optimize each separately.

First observe that (2) for $A$ with parameters $(s,h)$ is impossible if any set of at most $s$ coordinates contains the supports of $e,Ae,\ldots,A^he$ for a coordinate unit $e$. Indeed, put $J(t)=\iota_U L_U(t)=\sum_{a=0}^{h-1}J_a t^a$. Comparing coefficients on vectors supported in $U$ gives $J_0 A=I$, $J_a A=J_{a-1}$ for $1\le a<h$, and $J_{h-1}=0$ there. Thus

$$
e=J_0 A e=J_1 A^2 e=\cdots=J_{h-1} A^h e=0,
$$

a contradiction, also when $h=1$. Consequently $s<(1+w)^h$. If $A=C\boxplus B$ with $C$ of degree $\Delta$, then also

$$
s<|B|(1+\Delta)^h,
$$

where $|B|$ is the order of $B$, by taking the whole $B$ factor over a radius-$h$ ball of $C$.

Label the two centers 1 and 2 so that their degrees obey $\Delta_1\ge\Delta_2$. Both are positive since a zero center graph has no positive recovery threshold. Write $A_2=C_2\boxplus B_2$ for the decomposition in the second estimate. In the first estimate let $(s_2,h_2)$ be the parameters actually used to test $A_2$. The last bound, even if these parameters arose from a different decomposition, implies

$$
\frac{s_2}{(1+\Delta_1)^{h_2}}
\le |B_2|\le n/|C_2|.
$$

Let $L_1,L_2$ denote the two right sides of (3) and $t_1,t_2$ their respective thresholds on axis 3. In either case $L_i\le n t_i$. The cost contributed by the height of axis 3 in each denominator is at least $t_i^\kappa$, by the first observation and positive center degrees. Therefore

$$
L_1\le\frac{n^2}{|C_2|t_1^\kappa},
\qquad L_2\le\frac{n|C_2|}{t_2^\kappa}.
$$

Using $t_i\ge L_i/n$ and multiplying gives $(L_1L_2)^{1+\kappa}\le n^{3+2\kappa}$. Taking the smaller estimate proves the claim. Any improvement beyond this restriction would need information outside these two independent applications of (3), for example a bound using correlations of the two supports.

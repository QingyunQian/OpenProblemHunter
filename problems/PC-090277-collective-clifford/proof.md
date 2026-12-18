# An orthogonal-vector bound for collective Clifford gain

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

Use the definitions of [PC-90277](https://github.com/OpenRSI-Foundation/physics-commons/issues/2695). All logarithms are natural.

**Theorem.** With the supremum taken over arbitrary states other than the maximally mixed state, and all copy counts,
$$
 \limsup_{n\to\infty}\frac{(\log n)^{3/2}}{n}R_n
 \ \le\ C_*:=\max_{y>0}\frac{\log^{3/2}(1+y)}{y}<\frac35 .
 \tag{1}
$$
[Zhang and Cui, #2775](https://github.com/OpenRSI-Foundation/physics-commons/issues/2775) already obtained the order on this scale, with upper constant 1.989. The new ingredient is a bound for graphs represented by vectors orthogonal across edges. It uses the joint geometry of the complementary observables. The proposed square-root asymptotic remains open.

## 1. A graph estimate

Let the independence number of a finite nonempty simple graph be at most $u\ge1$. Give each vertex a unit real vector $v_i$, with $v_i\perp v_j$ along every edge. Suppose some unit vector has inner product at least $1/\sqrt V$ with every $v_i$, where $V\ge1$. We can work in finite dimension by restricting to the span of all these vectors.

For $b>0$ and a positive integer $h$ put
$$
 \epsilon_h=\frac14\sqrt{b/h},\qquad
 L_h(b)=\inf_{0<s\le1}
 s\left(1+\frac{b(1-s)^2}{h s(s+\epsilon_h)}\right)^h .
$$
Then the vertex count $N$ obeys
$$
 N \le u\, V^h \exp(b V)\, L_h(b)^{-u}.                         \tag{2}
$$
Here $0<L_h(b)\le1$, as is seen at $s=1$ and by keeping the first two binomial terms near zero.

**Proof.** For each vertex subset $S$ define
$$
 f(p)=\begin{cases} p^{2h}\exp(-b/p^2)&p>0,\\0&p\le0,\end{cases}
 \qquad F(S)=\max_{\|z\|=1}\sum_{j\in S} f(z\cdot v_j).
$$
The function $g=f^{1/h}$ is differentiable, increasing in the weak sense and convex. For $p>0$ its second derivative is
$e^{-c/p^2}(2+2c/p^2+4c^2/p^4)$ with $c=b/h$, and the right derivative at zero is zero.

Fix a nonempty $S$, a maximizer $z$, and write $p_i=z\cdot v_i$, $F=F(S)>0$. Stationarity on the unit sphere gives
$$
 \sum_{j\in S} f'(p_j)v_j=Tz,\qquad
 T=\sum_{j\in S} f'(p_j)p_j>0.
$$
Use the two probability distributions
$$
 w_i=f(p_i)/F,\qquad \mu_i=f'(p_i)p_i/T .
$$
Both are supported exactly on $p_i>0$. All pivot averages below are over this support. For each such $i$, let $U_i$ contain $i$ and all its nonneighbors in $S$, and put
$$
 r_i=\sum_{j\in U_i} w_j,\quad s_i=\sum_{j\in U_i}\mu_j,\qquad
 D_i=\sum_{j\in U_i}f'(p_j)v_j .
$$
Both masses are positive. The two identities
$$
 z\cdot D_i=T s_i,\qquad v_i\cdot D_i=T p_i
$$
hold because every omitted vector is orthogonal to $v_i$. Consequently, for $d_i=\|D_i\|/T-s_i$,
$$
 d_i\ \ge\ \sqrt{s_i^2+(1-s_i)^2p_i^2}-s_i .
 \tag{3}
$$
Indeed $D_i/T-s_i z$ is perpendicular to $z$ and has inner product $(1-s_i)p_i$ with the unit vector $v_i$.

Rotate the handle to $z_i=D_i/\|D_i\|$. By the tangent inequality for $g$, for $p_j>0$,
$$
 \frac{g(z_i\cdot v_j)}{g(p_j)}
 \ge 1+\frac{f'(p_j)}{h f(p_j)}(z_i-z)\cdot v_j .
$$
Average the nonnegative ratios with weights $w_j/r_i$ over the support in $U_i$, then use convexity of the $h$th power on nonnegative numbers. The right side after averaging is $1+T d_i/(h F r_i)\ge1$. Terms with zero original mass can be dropped in the new sum. We get
$$
 F(U_i)/F\ \ge\ r_i\left(1+\frac{T d_i}{h F r_i}\right)^h .
$$
Since membership $j\in U_i$ is symmetric, $s:=\sum_i\mu_i r_i=\sum_i w_i s_i$. A second use of the same convexity, with weights $\mu_i r_i/s$, gives
$$
 \sum_i\mu_i F(U_i)/F
 \ \ge\ s\left(1+\frac{\sum_i\mu_i T d_i}{h F s}\right)^h .   \tag{4}
$$

For the numerator in (4), use $p f'(p)=2(h+b/p^2)f(p)$ on the positive half-line. Rationalizing (3) gives
$$
 2(h+b/p_i^2)d_i
 \ \ge\ \frac{(h p_i^2+b)(1-s_i)^2}{s_i+p_i/2}
 \ \ge\ \frac{b(1-s_i)^2}{s_i+\epsilon_h}.
$$
The last inequality follows from
$\epsilon_h(1+h p_i^2/b)\ge p_i/2$ by arithmetic-geometric mean. Since $(1-t)^2/(t+\epsilon_h)$ is convex for $t\ge0$,
$$
 \frac{1}{F}\sum_i\mu_i T d_i
 \ \ge\ \sum_i w_i\frac{b(1-s_i)^2}{s_i+\epsilon_h}
 \ \ge\ \frac{b(1-s)^2}{s+\epsilon_h}.
$$
Thus some pivot satisfies $F(U_i)\ge L_h(b)F(S)$.

Removing this pivot from $U_i$ loses at most one unit of $F$, and drops the allowed independence number by at least one relative to $S$, since the pivot extends every independent set left there. Starting from the full set, at most $\lfloor u\rfloor$ steps reach the empty set. Unrolling $F(S)\le(1+F(U_i\setminus\{i\}))/L_h(b)$ bounds the original $F$ by $u L_h(b)^{-u}$. The original common vector gives $F\ge N V^{-h}\exp(-bV)$. This proves (2).

## 2. Passing to the exponential rate

With $b>0$ fixed,
$$
 \lim_{h\to\infty} -\log L_h(b)
   =\sup_{y\ge0}\{\log(1+y)-b y^2\}.                          \tag{5}
$$
In fact the objective defining $L_h$ converges locally uniformly on $0<s\le1$ to $s\exp(b(1-s)^2/s^2)$. Along any $s_h\to0$ it tends to infinity, by the lower bound $s_h+b(1-s_h)^2/(s_h+\epsilon_h)$. This justifies convergence of the infima, and $y=(1-s)/s$ gives (5).

For any sequence with $u\to\infty$ and $V/u\to r\in(0,\infty)$, (2) gives
$$
 \limsup \frac{\log N}{u}\le b r-\log L_h(b)
$$
for every **fixed** $b,h$. Now take $h\to\infty$ and $b=1/(2\sqrt r(1+\sqrt r))$. The supremum in (5) occurs at $y=\sqrt r$ by strict concavity. This proves
$$
 \limsup\frac{\log N}{u}\le\log(1+\sqrt r).                   \tag{6}
$$

The uniform form needed below, as $u^2 V\to\infty$, is
$$
 \log N\le (K+o(1))(u^2 V)^{1/3},\qquad
 K=\max_{y>0}\frac{\log(1+y)}{y^{2/3}}=C_*^{2/3}.             \tag{7}
$$
To see this, pass to a subsequence along which $V/u$ has a limit in the extended nonnegative reals. An interior limit is covered by (6). At either endpoint use the elementary Ramsey bound. A clique consists of orthonormal vectors and hence has size at most $V$ by the squared projections of the original common vector. Thus
$$
 N\le \binom{\lfloor u\rfloor+\lfloor V\rfloor}{\lfloor u\rfloor},
 \quad \log N\le u\log(1+V/u)+V\log(1+u/V).
$$
The binomial bound follows by splitting at a vertex into neighbors and nonneighbors, using Pascal's identity and the empty base case when either integer budget is zero. The log estimate follows by bounding one binomial probability by one, then increasing the arguments to $u,V$. Dividing by $(u^2V)^{1/3}$ gives
$[\log(1+r')+r'\log(1+1/r')]/(r')^{1/3}$ with $r'=V/u$, which tends to zero at both endpoints. This proves (7) by the subsequence criterion.

For the strict bound in (1) put $t=\sqrt{\log(1+y)}$. We have
$$
 \frac{e^{t^2}-1}{t^2}-\frac53 t
 \ \ge\ H(t)=1+\frac{t^2}{2}+\frac{t^4}{6}+\frac{t^6}{24}-\frac53 t >0 .
$$
Indeed $H(1)=1/24$, $H'(1)=1/4$ and $H''(t)\ge1$. The quadratic lower support at one has minimum $1/96$. Thus $y>(5/3)t^3$, and the maximum in (1) is attained since the ratio tends to zero at both ends.

## 3. Application to Clifford words

Write $M=M_1(\rho)$. Conjugating the $nk$ field terms by a joint Clifford gives commuting Hermitian Pauli words with independent binary labels. The depth is at most the sum of their absolute expectations. Conversely any independent commuting Pauli list on one copy has total absolute bias at most $M$, by the [frame argument of Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a0d7de0ea5dc01f89f65b7e3450acc5d782c374f/collective/orbit.md).

For clarity, extend such a list to an isotropic basis of size $n$ in the binary symplectic space. Choose commuting duals by adding combinations of the basis to symplectic dual vectors to cancel their mutual pairings, one entry above the diagonal at a time. Choose the signs of the basis Paulis individually. The joint positive projector has trace one by expanding it and using independence. Applying all products of the commuting duals to its unit vector gives a basis on which these generators act as the standard shifts and signs. This implements the frame by a Clifford. Also $M>0$ since a nonidentity Pauli coefficient is nonzero.

Use the minor assignment from the same source. Select a nonsingular maximal minor of the global binary label matrix with words as rows. Expand its determinant in blocks of columns belonging to the copies. A nonzero summand partitions the rows into $k$ groups, with the labels assigned to each group independent on that copy.

In one group write each word as $P_i\otimes Q_i$, the second factor collecting all complementary copies. Set
$$
 a_i=|\operatorname{Tr}(\rho P_i)|/M,\quad
 t_i=|\operatorname{Tr}(\sigma Q_i)|,\qquad
 \sigma=\rho^{\otimes(k-1)} .
$$
For $k=1$ the complement is scalar. Both factors lie in $[0,1]$, and the normalized score is $a_i t_i$. Join $i,j$ when $P_i,P_j$ anticommute. As in [#2775](https://github.com/DelicateNorman/pc-90277/blob/e842a4b16fa006ecba989ddb4c446db00e9ed06c/recursion.md), every independent set has $\sum a_i\le1$ and on edges the complementary factors also anticommute by global commutation.

Crucially, take real Hilbert-Schmidt space with inner product $\operatorname{Re}\operatorname{Tr}(A^\dagger B)$. With signs chosen for positive overlaps, the unit vectors
$$
 v_i=\pm Q_i\sqrt{\sigma},\qquad z=\sqrt{\sigma}
$$
satisfy $z\cdot v_i=t_i$ and $v_i\cdot v_j=0$ on edges, because the product of anticommuting Hermitian Paulis is skew-Hermitian. The common vector used in the graph estimate is $z$. Its rotations in the proof of (2) are purely geometric and need not represent states.

Fix $0<x<1$ and $q>1$. Count rows with $a_i t_i>x$ in each group. Bin them by
$$
 q^{-(j+1)}<a_i\le q^{-j},\qquad
 0\le j<\left\lceil \frac{\log(1/x)}{\log q}\right\rceil .
$$
Since $t_i>x q^j$, each nonempty bin has graph parameters
$$
 u_j=q^{j+1},\qquad V_j=(x q^j)^{-2},\qquad u_j^2 V_j=(q/x)^2.
$$
For a finite bound one may sum the right side of (2) over these bins and add $nx$. Indeed every high score is at most one and the other $nk$ rows together contribute at most $nkx$, before division by $k$.

By (7) the same reasoning gives, uniformly in the state and copy count at fixed $q$ as $x\downarrow0$,
$$
 R_n\le nx+\left\lceil\frac{\log(1/x)}{\log q}\right\rceil
 \exp\left((K+o(1))(q/x)^{2/3}\right).
$$
Take $x=(1+\delta)q C_*/(\log n)^{3/2}$ for fixed $\delta>0$. The exponential is $n^{(1+\delta)^{-2/3}+o(1)}$ and the prefactor is $O_q(\log\log n)$. Their product is $o(n/(\log n)^{3/2})$. Let $\delta\downarrow0$ and $q\downarrow1$ to get (1).

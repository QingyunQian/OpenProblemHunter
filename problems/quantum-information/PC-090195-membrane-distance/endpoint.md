# PC-90195 · Balanced XYZ products with quadratic distance in the axis length

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** There are binary XYZ products with uniformly bounded input row and column weights, all six input dimensions of order $n$, and

$$
N=\Theta(n^3),\qquad K=\Theta(n^3),\qquad D=\Theta(n^2).
$$

Here $n$ runs along an infinite sequence. In particular $K/N$ is bounded below by a positive constant and the distance is $\Omega(N^{2/3})$.

We use the [thin-strip reduction](thin.md), [bounded-cost inverses](strips.md), [trajectory counting and spectral repair](krylov.md) and [circuit construction](circuit.md). The argument uses the XYZ-product conventions of [Leverrier, Apers and Vuillot](https://arxiv.org/abs/2011.09746) and builds on the quotient and polynomial methods of [Zhang and Cui, #2423](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423) and the two-test argument of [#13057](https://github.com/OpenRSI-Foundation/physics-commons/issues/13057).

## 1. Axes and the relevant operators

For a binary input matrix $H$ the corresponding adjacency is $\left(\begin{smallmatrix}0&H^{\mathsf T}\\H&0\end{smallmatrix}\right)$. Write $A,B,C$ for the three adjacencies acting on their separate binary tensor factors. Put

$$
P=A+C,\qquad Q=B+C .
$$

Even check parity indexes qubits, odd parity generators. Take $u,v$ as indicators of anticommutation with the first two Pauli directions. The third indicator is $u+v$, so the Pauli weight is the size of the union of the first two supports. Commutation and multiplication by stabilizers respectively give

$$
Pu=Qv,\qquad (u,v)\longmapsto (u+Qw,v+Pw)
\tag{1}
$$

for an odd-site vector $w$. These follow by summing the three incident anticommutation indicators at each generator and by taking the anticommutation indicators of a generator product.

### Circuit axis

Use the [circuit axis](circuit.md) with $n$ input symbols over $\mathbb F_4$ and $s_c=\Theta(n)$ gates. It has $2(n+2s_c)$ binary bits, $4s_c$ checks and invertible check Gram matrix. We use the following consequences of its construction. Its binary maximum degree $\Delta$ is fixed. Its kernel is supported on bits and has minimum weight at least $\delta_C n$ for some $\delta_C>0$. There is an even power of two $H<\tfrac14\log_2 n$ such that

$$
C(1+C^H)=0.
$$

Thus $\Pi=1+C^H$ is the projection onto $\ker C$ along $\operatorname{im} C$. The sole possible nonzero eigenvalue is $1$. For any set $T$ of at most $\kappa_C n$ binary coordinates there is a power of two $h=O(\log(2+|T|))$ such that

$$
\text{if }y,Cy,\ldots,C^{h+1}y\text{ are supported on }T,
\quad (1+C^h)y=0 .
\tag{2}
$$

Any larger power of two can be used in (2), since the antecedent includes the shorter history and $1+t^h$ divides $1+t^{2h}$. The constants in (2) need not be small.

### Two random axes

Choose a fixed integer $g>16(5+\Delta)$ and a sufficiently large fixed degree $d$ divisible by $2g$. The first two graphs each have $n$ left and $n$ right vertices. The left vertices carry bits and the right vertices checks, of respective local dimensions $r_L=d/g$, $r_R=d/(2g)$ before binary expansion. Use the uniform socket matching and rank-one edge blocks in [the trajectory lemma](krylov.md). At every vertex on a given side of a given axis use the same binary port matrix. Choose the four matrices so that

* the row code of each has minimum weight at least $d/4$, excludes the all-ones vector, and has dual distance at least $\delta d$ for a fixed $0<\delta\le1/4$,
* its columns split into disjoint bases, and
* for either side on each axis the pair of row codes $D,E$ has the uniform product-expansion constant $\rho>0$ required in the thin-strip lemma for $(D,E),(D^\perp,E),(D,E^\perp)$.

Such choices exist for all sufficiently large multiples of $2g$. Sample independent fair binary matrices. The distance conditions hold with probability tending to one by a union bound, since $H_2(1/4)<1-1/g$ and one can choose $H_2(\delta)<1/(2g)$. The probability that any row code contains the all-ones vector tends to zero. Conditional on full row rank the row spaces are independent and uniform, and taking a dual preserves uniformity at the complementary dimension. [Kalachev and Panteleev, Theorem 1](https://arxiv.org/pdf/2206.09973#page=7) gives the simultaneous product expansion with probability tending to one by a finite union bound. A prescribed partition into bases has probability bounded below by a positive constant as $d$ grows, by the formula $\prod_{i=1}^r(1-2^{-i})$ for the probability that each independent square block of size $r$ is invertible. The number of such blocks is fixed. Hence the conditions intersect for large enough $d$, with $\delta,\rho$ chosen before fixing $d$.

We require simple graphs and

$$
d|X|-|N(X)|\le2|X|\qquad (|X|\le\xi n)
\tag{3}
$$

for some fixed $\xi>0$. For $x\le n/2$, exposing the $dx$ sockets of a set on one side gives conditional probability at most $2dx/n$ of a repeated neighbor at each exposure. The union bound for at least $2x$ repeats on any set of size $x$ is

$$
\binom n x\binom{dx}{2x}(2dx/n)^{2x}\le(C_d x/n)^x .
$$

Summing to sufficiently small $\xi n$ gives $o(1)$ on both sides. The two sides have disjoint opposite vertex sets, so (3) holds also for mixed sets. Simplicity has limiting probability $\exp(-(d-1)^2/2)>0$ at fixed $d$. Indeed the expected number of double-edge witnesses is $n^2\binom d2^2 2/[(dn)(dn-1)]$. In each fixed factorial moment, disjoint-vertex choices give the corresponding power of its limit. Other compatible distinct witnesses contribute $O(1/n)$ since a connected overlap component with multiple witnesses has more prescribed socket pairs than vertices. This gives the Poisson limit by factorial moments.

For support of size $x\le\xi n$, at least $dx/4$ outgoing ports carry a nonzero symbol, and at most $4x$ incidences hit nonsingleton receivers by (3). All other nonzero ports give nonzero output blocks. This gives in particular the minimum-support hypothesis for full row rank in Section 7 of [the trajectory lemma](krylov.md). Apply that section with $\Theta=\{0,1\}$ to both graphs. The repairs may be made over $\mathbb F_4$, in its symmetric binary representation of dimension $e=2$. Thus both repaired matrices have full row rank and invertible check Gram matrices, and both adjacencies exclude eigenvalue $1$. Only $O(\log n)$ vertices of each graph have their port matrix changed. The local row codes retain their minimum distances over the extension. Indeed a nonzero extended codeword has at least one nonzero binary component in the binary row code before the local change of basis, which preserves the extended row space.

We also require the trajectory exclusion, including Sections 7–8 there, for length at most $(2/5)\log_2 n$ on the original binary graphs. We shall choose a small fixed density bound below. The high-probability requirements can all be intersected with simplicity. In particular, on the repaired operator a controlled trajectory returning to zero cannot have a state supported on at least the chosen density of vertices if both the control-record entropy and the maximum fraction of controlled vertices are sufficiently small. We use the density divided by $e$ on the unmodified graphs. Each scalar component has only $O(\log n)$ additional control locations from the repair. All uses will have length at most $(1/3)\log_2 n$, leaving room for a fixed number of extra steps. The bounds apply to arbitrary controls selected after seeing both graphs.

### Dimension and logical detection

The first two axes have $er_Ln$ bits and $er_Rn$ checks apiece. Since $1$ is absent from $A$, $P$ is invertible on the $\operatorname{im} C$ summand by triangularization over the algebraic closure. A generator relation satisfies $Pw=Qw=0$. It therefore lies in $\ker A\otimes\ker B\otimes\ker C$, supported on bits. There are no relations on odd sites. For bit and check counts $n_i,m_i$, the even and odd dimensions are half the sum and difference of $\prod_i(n_i+m_i)$ and $\prod_i(n_i-m_i)$ respectively, in that order. Hence

$$
N=\Theta(n^3),\qquad K=\prod_i(n_i-m_i)=\Theta(n^3).
$$

If $\Pi u=\Pi v=0$, then the commuting pair is a stabilizer, by taking $w=P^{-1}v$ on the image summand. Indeed $P,Q$ commute and $P$ reverses parity. This detection criterion needs no separation between $A$ and $B$.

## 2. A representative supported on crossing strips

Suppose for contradiction that a sequence of nontrivial commuting errors has weight $o(n^2)$. We count occupied vertex blocks on each of the first two axes, and scalar coordinates on the third. This changes weights by fixed factors only.

Apply the [thin-strip lemma](thin.md) with the repaired vertices as additional permanent seeds. Their number $O(\log n)$ on either axis adds to the seed bound and leaves the retained-weight contraction unchanged. On the retained rectangle the source and target port matrices are unmodified. Treat the two extension components as separate binary labels on the third coordinate, with $C$ acting independently on each copy. The local proof then uses only binary port matrices, one pair of labels at a time, with common exceptional sets. An edge leaving the retained rectangle may mix labels at a repaired endpoint, increasing the bound on newly touched sites by a factor at most $e^2$. Thus the two extension factors are never identified. One can use the line cutoff $\delta\xi n/4$ for seeding, which also ensures the heavy-center estimates are inside the range of (3).

The resulting weight is $o(n^2)$ and the two strips have widths $o(n)$. By (3) any nonempty subset of a strip has a vertex losing at most five private outside neighbors, counting at most four nonsingleton incidences per vertex on average and at most one singleton endpoint in the set per vertex on average. Apply Sections 3–4 of the [bounded-cost inverses](strips.md). Their strict cost condition holds since

$$
(d/4-5)/r_L-5-\Delta>0.
$$

For inversion on either axis the other axis supplies arbitrary binary labels, while only the chosen axis uses arithmetic over $\mathbb F_4$. The resulting maps are binary linear. We get a commuting pair of weight $o(n^2)$ with $u$ supported on a $B$ strip $J$ and $v$ on an $A$ strip $I$, where $|I|+|J|=o(n)$.

Close $I$ by successively adding any vertex with more than $d/16$ neighbors in the current closed one-step neighborhood. Call the final set $R_A$, and use $R_A^+$ for its closed one-step neighborhood. Up to the cutoff $\xi n$, at any stage $R$,

$$
(d-2)|R|\le |R^+|\le(d+1)|R|-(d/16)(|R|-|I|).
$$

For sufficiently large $d$ this implies $|R|\le2|I|$, so the cutoff cannot be reached. Do the same on $B$ starting at $J$. Each vertex outside $R_A$ has at most $d/16$ neighbors in $R_A^+$, and likewise on $B$.

Fix bounded-cost inverses $J_A,J_B$ for $P,Q$ on the respective sets $R_A,R_B$. Thus $J_A P$ fixes inputs supported on $R_A$, and $J_B Q$ fixes inputs supported on $R_B$. The two inverses commute since each is made from operators on its own axis and powers of $C$. They commute with $C$ and with the opposite operator $Q,P$ respectively. Apply the stabilizer with $w=J_Av$ and then, on the updated pair, the one with $w=J_Bu$. The result is

$$
u'=(1+QJ_B)(1+J_A P)u,\qquad
v'=(1+P J_A)(1+J_B Q)v .
$$

These factorizations use (1) and the indicated commutations. The cost bounds permit choices giving total weight $o(n^2)$, by taking successive expectations for independent inverses. The results are supported on $R_B^+$ for $u'$ and $R_A^+$ for $v'$. Since $J_A P,J_B Q$ are idempotent, we have, dropping primes,

$$
J_A P u=0,\qquad J_B Q v=0 .
\tag{4}
$$

The same holds after any polynomial in $C$ is applied to both components. In particular, if a coordinate slice of a filtered $u$ at a fixed binary coordinate of $B$ is supported on $R_A$, it vanishes by (4). The analogous assertion holds for $v$. The inverse maps are now fixed for the rest of the proof.

## 3. A local polynomial on a light slice

A slice of $u$ at a binary coordinate of $B$ is a matrix $X$ on $A,C$. Write $X_c$ for its vector at the third coordinate $c$ and use $|\cdot|$ for the number of occupied $A$ vertices. For any polynomial filter of the pair, its slices satisfy

$$
(A+C)X=S,\qquad \operatorname{supp}_A S\subseteq I'\subseteq R_A^+,\qquad J_A P X=0 .
\tag{5}
$$

Here $I'$ can be taken as the occupied vertices of the filtered $v$ on $A$, since $S$ is the corresponding slice of $Qv$. The same proof works for $v$ with the two axes interchanged.

Let $t_c$ count the support of $X_c$ outside $R_A$. When $t_c\le\xi n$, singleton counting as in Section 1 gives at least $D_* t_c$ nonzero output blocks of $A X_c$ outside $R_A^+$, where

$$
D_*=d/4-d/16-4>\Delta.
$$

Contributions from $R_A$ cannot reach them. Thus (5) implies

$$
D_* t_c\le\sum_{c'\sim c} t_{c'} .
\tag{6}
$$

In particular if all $t_c\le\xi n$, the maximum principle gives $t_c=0$ everywhere, and (4) gives $X=0$.

**Local assertion.** For sufficiently large $n$ let $m\to\infty$, $m<(\log_2 n)^2$, and $M=m^b$ for a fixed $b\ge1$. Suppose $|I'|\le n/m$ and $\sum_c |X_c|\le nM$. Then

$$
(1+C^L)X=0
\tag{7}
$$

for a common power of two $L=O(\log M)$, independent of the particular slice and of $b$ except through $M$. The implicit constant depends on the three constructed axes only. We may take $L$ even.

To prove this, close the **current** set $I'$ by the rule in Section 2 to obtain $R'$ of size at most $2n/m$. This step keeps the controls small even if the original $R_A$ is much larger than $I'$. Denote by $t'_c$ the support count outside $R'$ and by $H_X=\{c:t'_c>\xi n\}$ the heavy sites. Estimate (6) holds with $t'$ because the right-hand side of (5) is supported on $I'$. We have $|H_X|\le M/\xi$. Put $\lambda=\Delta/D_*<1$ and let $T$ be the radius-$r$ neighborhood of $H_X$ in the third graph, where $r=\lceil 3\log_{1/\lambda} M\rceil$. Summing (6) for the current closure over sites of distance greater than $j$ gives

$$
\sum_{\operatorname{dist}(c,H_X)>j} t'_c
\le\lambda\sum_{\operatorname{dist}(c,H_X)>j-1}t'_c\qquad(j\ge1).
$$

Therefore $|T|\le (M/\xi)(1+\Delta)^r=M^{O(1)}=o(n)$ and $\sum_{c\notin T}t'_c\le \lambda^r nM\le n/M^2$. If there are no heavy sites then $T=\varnothing$ and all $t'_c=0$ by (6). The set $D$ obtained by adjoining to $R'$ the $A$ supports of all $X_c$ for $c\notin T$ thus has size at most $2n/m+n/M^2$ and contains $I'$.

Choose the common $L$ by rounding a uniform upper bound in (2) for these $T$ up to an even power of two. With $\pi$ denoting restriction to $T^c$, equation (2) implies a matrix identity

$$
1+C^L=\sum_{i=0}^{L+1} M_i\pi C^i.
\tag{8}
$$

Indeed the kernel of the map stacking the $\pi C^i$ is contained in the kernel on the left, so the latter map factors through the former by extending a linear map from its image. The matrices $M_i$ may be dense and may depend on the slice. By (5),

$$
C^i X=A^i X+\sum_{j=0}^{i-1} A^j C^{i-1-j} S .
$$

Substituting in (8) gives

$$
Y=(1+C^L)X=\sum_{i=0}^{L+1} A^i Z_i,\qquad
\operatorname{supp}_A Z_i\subseteq D .
\tag{9}
$$

This support bound holds because every term of a coefficient before applying powers of $A$ comes from $\pi X$ or a third-axis transform of $S$.

Put $l=L+1$, $Y_k=\sum_{i=k}^l A^{i-k} Z_i$ for $0\le k\le l$, and $Y_{l+1}=0$. Define $E_k=Y_{k-1}+CY_k$ for $1\le k\le l+1$. We have $E_{l+1}=Z_l$ and

$$
A E_k=E_{k-1}+Z_{k-2}+C Z_{k-1}\quad (2\le k\le l+1),
\qquad
A E_1=(1+C^L)S+C Z_0 .
\tag{10}
$$

At each fixed $c$ these are a controlled trajectory from zero back to zero, in decreasing order of $k$, with controls supported on $D$. In the initial assignment use $Z_l$. At the end add $(1+C^L)S+C Z_0$ as the last control to get a zero state, so the terminal equation is exact. Its length is $O(\log M)=O_b(\log m)$, and its entropy budget by the elementary control bound is $O_b(\log^2 m/m)=o(1)$. It lies within the time bound because $m$ is at most polylogarithmic. Choose a fixed small $\alpha>0$ as the density excluded by the trajectory lemma. Every column of every $E_k$ has weight less than $\alpha n$.

We spell out the resulting bound on the $Y_k$, since small controls alone need not keep those states sparse. Put $D_0=d/4-4$ and take $0<\lambda_0<\xi$ so small that $\Delta\lambda_0<\xi/2$. Take $\alpha<\xi/2$ small enough that $2\alpha<(D_0-\Delta)\lambda_0$. Descend from $Y_{l+1}=0$. If every column of $Y_{k+1}$ has weight at most $\lambda_0 n$, the equation $Y_k=E_{k+1}+CY_{k+1}$ first gives weight less than $\xi n$ for every column of $Y_k$. For $k\ge1$,

$$
(A+C)Y_k=E_k+Z_{k-1}.
$$

The ordinary singleton bound on $A$ now gives $(D_0-\Delta)\max_c |Y_{k,c}|\le\alpha n+|D|<2\alpha n$. Thus the $\lambda_0 n$ bound propagates. At $k=0$ the preliminary bound $|Y_{0,c}|<\xi n$ suffices. Indeed $(A+C)Y_0=(1+C^L)S$ is supported on $R_A^+$, so (6) for the **fixed** closure implies $Y_0$ is supported on $R_A$. By (4) it vanishes. This proves (7).

## 4. Reducing the number of surviving slices

From now on $(u,v)$ denotes the fixed pair at the end of Section 2. For a filtered pair count its size $W$ as the sum of the weights of all binary-coordinate slices of $u$ along $B$ and of $v$ along $A$, using vertex blocks for the varying axis within a slice. Initially $W_0=o(n^2)$. Write $s$ for the total number of nonempty slices of these two kinds. Initially $s_0=o(n)$ since the block sizes are bounded. At each stage the $A$ support of the filtered $v$ and the $B$ support of the filtered $u$ each have at most $s$ vertices. Filtering by any polynomial in $C$ cannot create a new nonempty slice.

Set $g_0(t)=1$. At stage $j$ use

$$
(u_j,v_j)=(g_j(C)u,g_j(C)v),
$$

and write $W_j,s_j$ for their counts. Stop if $s_j=0$ or $s_j\le n/(\log_2 n)^2$. If $s_j=0$, the conclusion $\Pi u=\Pi v=0$ already holds since all filters used below have constant term one. Otherwise put $m_j=n/s_j$. Every performed stage has $m_0\le m_j<(\log_2 n)^2$, with $m_0\to\infty$ along the sequence.

There is a fixed $p\ge1$ such that the choice of $L$ in (7) satisfies

$$
1+\Delta^L\le M^p .
$$

Choose integers $K_*,B_*\ge2$ with

$$
K_*+p(K_*+B_*+1)\le K_* B_* ,
$$

for example $K_*=B_*=\lceil10(p+1)\rceil$. This order of choices permits an arbitrarily large $p$. Inductively suppose $W_j\le n^2 m_j^{K_*}$, true initially. Take

$$
M_j=m_j^{K_*+B_*+1},\qquad
g_{j+1}(t)=g_j(t)(1+t^{L_j}),
$$

where $L_j$ is the common choice in (7) for $M=M_j$. The support $I'$ in (5) has size at most $s_j=n/m_j$ for either direction. Hence all slices of weight at most $nM_j$ disappear, and

$$
s_{j+1}\le W_j/(nM_j)\le n/m_j^{B_*+1},
\qquad
W_{j+1}\le (1+\Delta^{L_j})W_j\le n^2 m_j^{K_* B_*}.
$$

If $s_{j+1}>0$ then $m_{j+1}\ge m_j^{B_*}$, proving the inductive bound. Each nonempty step multiplies $\log m_j$ by at least $B_*$. The process therefore stops after $O(1+\log\log\log n)$ steps. In particular, writing $J_*$ for the stopping index, for each performed stage we have

$$
\deg g_{j+1}=\sum_{i=0}^j L_i=O(\log m_j).
\tag{11}
$$

The statement applies even when $m_{j+1}$ jumps far beyond the stopping threshold. No upper bound on the weight of the final filtered pair is required.

## 5. Short recurrences for the original controls

Return to any one **original** slice $X$ of the pair fixed in Section 2, with $(A+C)X=S$ as in (5). Consider the control string $(C^k S)_c$, $0\le k\le H$, at a fixed third coordinate $c$. We prove it has vanishing control-record entropy in the sense of Section 8 of [the trajectory lemma](krylov.md), uniformly over the slice and the coordinate.

Classify each $A$ vertex $a$ according to the first step at which the entire vertex slice of the opposite component $v$ is killed. Vertices already zero need no record. At stage $j$ the class that survives $g_j(C)$ and is killed by $g_{j+1}(C)$ has size at most $s_j$. Indeed each surviving vertex has a surviving binary-coordinate slice. Since $S$ is a slice of $Qv$ and $Q$ acts on $B,C$ only, one has

$$
g_{j+1}(C) S(a,:)=0
$$

at each vertex in this class. This equality holds for every coordinate in its block. Consequently the scalar strings of $(C^k S)_c$ there obey a common monic recurrence of degree $\deg g_{j+1}$. This follows by multiplying the equality by $C^i$ and taking coordinate $c$ for successive $i$. There are at most $n/(\log_2 n)^2$ surviving vertices at termination, on which we impose no recurrence. The same statements hold with $A,B$ interchanged.

The record estimate in Section 8 now gives an entropy bound on either side of the original graph of

$$
\sum_{j<J_*}\left[H_2(1/m_j)+O(\log m_j/m_j)\right]
 +H_2(1/(\log_2 n)^2)+O(1/\log n)=o(1).
\tag{12}
$$

The sum tends to zero since $m_0\to\infty$ and $m_{j+1}\ge m_j^{B_*}$ whenever both terms occur. The bound is uniform even if the stopping test succeeds initially, in which case the sum is empty. The number of possible class specifications is $2^{o(n)}$. One may specify all counts $s_j$ and all polynomials $g_{j+1}$, with at most $O(1+\log\log\log n)$ stages and degrees $O(\log\log n)$. Membership of individual vertices is accounted for by the entropy terms in (12). All controls are supported on the fixed $R_A^+$ of size $o(n)$. The same method works on the repaired graph componentwise, since the recurrence is binary and the repair adds only $O(\log n)$ possible control locations. Crucially the estimate concerns the original $S$, with no dense local maps from (8) applied to its strings.

## 6. The third-axis projection vanishes

Fix a sufficiently small constant $\theta>0$ and an original slice $X$ as above. At any coordinate $c$ with $|X_c|\le\theta n$, set

$$
y_k=(C^k X)_c,\qquad 0\le k\le H+1 .
$$

Then $y_{k+1}=A y_k+(C^k S)_c$ and $y_{H+1}=y_1$ since $C^{H+1}=C$. The first vector $y_0$ has support at most $\theta n$ and $y_1$ has support at most $d\theta n+o(n)$. We can therefore start the controlled trajectory at $y_0$ and end at zero by adding $y_1$ to the last control, using the states $y_0,\ldots,y_H,0$. The extra controls have entropy as small as desired by taking $\theta$ sufficiently small after fixing the density threshold. The string of the other controls has entropy $o(1)$ by (12). The maximum fraction of controlled vertices at any one time is also small enough. The time bound is satisfied by $H<\tfrac14\log_2 n$.

To make the uniformity explicit, on the binary graphs use the entropy and per-time activity cutoffs $\epsilon_0,\tau$ of Sections 6 and 8 of the trajectory lemma with density $\alpha/e$. Before sampling the graphs allow all count and monic polynomial profiles of the indicated lengths for which the numerical bound (12), using the actual recurrence degrees times $r_L$, is less than $\epsilon_0/3$ and $\sum_{j<J_*}1/m_j+1/(\log_2 n)^2<\tau/3$. Select $\theta$ so that $h_*(\theta)+h_*(2d\theta)<\epsilon_0/3$ and $2d\theta<\tau/3$, where $h_*(p)=H_2(p)+r_Lp$. Allow arbitrary offsets satisfying these two support bounds at the initial and final times. Include arbitrary repair offsets at $O(\log n)$ common vertices, costing $o(1)$ in both cutoffs. The class count is subexponential and the actual profiles eventually belong to these predeclared classes. For (10) the same test uses the ordinary bound $(L+3)h_*(2/m+1/M^2)+o(1)$ and unrestricted support choices within those per-time budgets.

The entropy exclusion forces every state to have support less than $\alpha n$. In particular

$$
|(\Pi X)_c|=|y_0+y_H|\le(\theta+\alpha)n<\xi n.
$$

Since $A\Pi X=\Pi S$ is supported on $R_A^+$, singleton counting outside that neighborhood forces $(\Pi X)_c$ to be supported on $R_A$. This holds for every light coordinate of the slice.

Each original slice has weight $o(n^2)$ uniformly, by the total weight bound **before** the polynomial filters. Hence there are $o(n)$ coordinates $c$ with $|X_c|>\theta n$. Outside $R_A$, every binary row of $\Pi X$ is a word of $\ker C$ supported on these $o(n)$ coordinates. Linear distance of $\ker C$ makes it zero. Thus $\Pi X$ is entirely supported on $R_A$, and (4) makes it zero. Applying the symmetric argument to every original slice of $v$ gives

$$
\Pi u=\Pi v=0.
$$

By the detection argument in Section 1 the commuting error is a stabilizer. This contradicts the assumed nontrivial sequence. A failure of the lower bound $\Omega(n^2)$ would have supplied just such a sequence, so the lower bound follows.

For the matching upper bound choose nonzero bit kernel words $a\in\ker A$ and $c\in\ker C$ and a bit coordinate $b$ outside $\operatorname{im}B$, meaning its unit vector $e_b$ lies outside that image. Such a coordinate exists by the positive bit kernel dimension. The pair $u=a\otimes e_b\otimes c$, $v=0$ commutes. Its $u$ component cannot be $Qw$ since applying $\Pi$ would give $u=B\Pi w$. It has weight $O(n^2)$, proving the theorem.

## 7. Dependencies of constants

Fix the circuit family first. Choose $g$, then local distance and product-expansion constants, then $d$ large enough for the thin-strip contraction, the inverse bound and $D_*>\Delta$. Fix the port matrices and $\xi$ from (3). Choose $\lambda_0,\alpha$ as in Section 3, require the trajectory property at density $\alpha/e$ before repair, and fix $\theta$ small enough for the final entropy test. The constants in the local assertion now determine $p$ and hence $K_*,B_*$. No choice of circuit degree or local recovery speed depends on these later exponents. All degrees and local dimensions are fixed independently of $n$.

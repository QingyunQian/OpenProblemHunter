# Transfer of three-input local identities in dimension two

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This lemma works with arbitrary abelian-group values. Its intended application is to a sum of local phase functions with values in $\mathbf R/\mathbf Z$. No discreteness of the individual angles is required.

## 1. Geometric data

Let $X$ be a finite regular cell complex of dimension at most two, with a metric on its vertices. Use cellular chains over $\mathbf Z$ with any chosen orientations. For a set of vertices $P$ let $X[P]$ consist of all cells whose vertices belong to $P$. We use complexes in which the closure of each cell is a union of cells and all its faces have vertices among its vertices. Graphs and triangulated or square complexes suffice.

Let $B$ be a set of exceptional vertices, possibly empty. Fix $r\ge0$ and $R_0>r$. We use the following radii,
$$
                R_j=3^j R_0,\qquad L_j=(3^j-1)R_0
                          \quad(0\le j\le5).
$$
Write $B_R(v)$ for a closed ball in the metric. For every $v\notin B$ and each $R\in\{R_0,\dots,R_4\}$ suppose $X[B_R(v)]$ has an exact augmented cellular chain complex with integer coefficients. Equivalently for these nonempty two-dimensional or lower complexes,
$$
    \widetilde H_0=0,\qquad H_1=0,\qquad H_2=0 .
$$
A contractible ball satisfies these conditions. The exact complex is split exact as a complex of abelian groups because the boundary images are free abelian. Consequently a zero-chain of total coefficient zero can be joined by a one-chain, a one-cycle bounds a two-chain, and a two-cycle is **zero**, with arbitrary constant abelian coefficient group. All three assertions take place inside the same ball. No analogous assumption is made on the homology of all of $X$.

Let $A\subseteq C\subseteq\mathbf F_2^n$ be binary spaces. Assign each coordinate $j$ a vertex $q_j$. Let $a_i$, $i\in I$, be any list of rows spanning $A$, with row centers $p_i$ among the vertices. Require
$$
                  a_i(j)\ne0\quad\Longrightarrow\quad
                           \operatorname{dist}(p_i,q_j)\le r.
$$
Neither centers nor rows need be distinct. Write $J(P)=\{j:q_j\in P\}$. Require the restriction equality
$$
         C|_{J(B_{R_5}(v))}=A|_{J(B_{R_5}(v))}\quad
                              \text{for every vertex }v.           \tag{1}
$$
Put $D=J(\{v:\operatorname{dist}(v,B)\le L_5+R_5\})$, with $D=\varnothing$ for empty $B$. Distances to sets use the minimum distance to a member.

**Lemma.** Let $M$ be any abelian group. Suppose $f:C^3\to M$ is a sum of functions, each of which reads its three inputs only at coordinates in $J(B_{R_0-r}(v))$ for some one vertex $v$ and vanishes if any one of those restricted inputs is zero. If $f$ vanishes on $A^3$, then
$$
                  f(x,y,z)=0
       \quad\text{whenever } x,y,z\in C\text{ all vanish on }D.     \tag{2}
$$

## 2. Local coefficient groups

For any vertex set $P$ define two groups of integer-valued functions. The first, $F(P)$, consists of functions on the binary row variables $t_i$ with $p_i\in P$ which vanish at the zero assignment. The second, $U(P)$, uses the physical coordinates whose row variables are available there. More precisely put
$$
       J_-(P)=\{j:B_r(q_j)\subseteq P\},\qquad
       U(P)=\{\text{functions }A|_{J_-(P)}\to\mathbf Z
                                  \text{ vanishing at zero}\}.
$$
Pull back along $t\mapsto (\sum_i t_i a_i)|_{J_-(P)}$ to embed $U(P)$ in $F(P)$. This uses just the indicated variables by the support condition, and the assignment map is surjective by spanning. The inclusion splits as a homomorphism of abelian groups by choosing a section sending zero to zero. Denote the quotient by $Q(P)$. All three groups have natural maps for inclusions of vertex sets. For $U,F$ these are pullbacks by restriction, and for $Q$ they are the induced maps. We never require that the maps on $Q$ be injective or that the chosen splittings be natural.

For a cell $\sigma$ at scale $R$ take
$$
                     P_R(\sigma)=\bigcap_{v\text{ vertex of }\sigma} B_R(v).
$$
For a face $\tau$ of $\sigma$ this set lies inside $P_R(\tau)$. A notation such as $UQF$ means $U\otimes_{\mathbf Z} Q\otimes_{\mathbf Z} F\otimes_{\mathbf Z} M$, all three factors evaluated at the same set $P_R(\sigma)$. For a choice $T$ of three factors let $C_p^R(T)$ be the direct sum of these groups over $p$-cells, with boundary given by the incidence signs and the maps to faces. The cellular identity $\partial^2=0$ persists by functoriality. The complexes map forward as the radius increases. Replacing a single factor using
$$
                     0\longrightarrow U\longrightarrow F
                         \longrightarrow Q\longrightarrow0        \tag{3}
$$
gives an exact sequence in each chain degree, even for $M$ with torsion, by the pointwise splitting. Lifting chains can always be done cell by cell on their support.

Write $\mathcal D_L=X[\{v:\operatorname{dist}(v,B)\le L\}]$. An error at step $j$ will mean any chain supported in $\mathcal D_{L_j}$. Boundaries of errors remain errors. A chain map induced by an inclusion of groups or enlargement of radius never enlarges its set of cells.

## 3. Filling when one factor is $F$

For $0\le j<5$ set $R=R_j$ and $L=L_j$. Here $R_{j+1}=3R$ and $L_{j+1}=L+2R$. Suppose $T$ has at least one $F$ factor. For a one- or two-chain $b\in C_p^R(T)$ assume $\partial b$ is supported in $\mathcal D_L$. Then at radius $3R$ the chain $b$ is a boundary up to a chain supported in $\mathcal D_{L+2R}$. In degree two this states that its image is supported in that enlarged exceptional subcomplex. We also use the degree-zero statement for $T=FFF$ when the sum of all coefficients pulled to the entire vertex set is zero.

To prove these assertions, expand one $F$ factor in its integral basis of nonempty square-free monomials in the row bits. This is a basis by triangular evaluation on subsets, with unit diagonal. The maps for larger sets send each basis monomial to the same monomial. Work with a fixed monomial and choose one row in it, of center $p$. Every vertex of each cell carrying this monomial lies in $B_R(p)$. If $\operatorname{dist}(p,B)\le L+R$, these cells lie in $\mathcal D_{L+2R}$ and we can leave them as errors.

Otherwise every such cell and all its faces are disjoint from $\mathcal D_L$. Map their coefficients to the groups on the **common** vertex set $P=B_{2R}(p)$, which contains all their original sets $P_R(\sigma)$ by the triangle inequality. In degrees one and two this gives a cycle with constant coefficients on $X[B_R(p)]$, since the boundary of the monomial component was zero there. In degree zero for $FFF$, the sum of this monomial component is zero after passage to $P$. Indeed it is zero after passage to all vertices by the independence of the chosen basis, and the $F$ groups on $P$ embed as direct summands in the corresponding global ones by that same basis.

Fill with these constant coefficients in $X[B_R(p)]$ using Section 1. In degree two the resulting statement is vanishing of the cycle with the common coefficients. For every cell $\tau$ in that ball, $P\subseteq P_{3R}(\tau)$ by the triangle inequality. Push the filling to these groups. The original coefficients enlarged to scale $3R$ are the same whether mapped directly or through $P$, including for the quotient factors. This proves the assertions after summing over monomials.

## 4. Removing the three free factors

Represent $f$ by a zero-chain $a\in C_0^{R_0}(UUU)$ at the specified centers of its summands. Their permitted input bits lie in $J_-(B_{R_0}(v))$ by the triangle inequality. Equality (1) identifies the local input patterns for $C$ and $A$. The tensor notation realizes every such $M$-valued function of three arguments by using nonzero point indicators in each factor. Its image in $FFF$ has zero total coefficient on all row assignments, because the three assignments independently parametrize $A^3$ and $f$ vanishes there. The point-indicator bases identify a zero function with the zero tensor, also for arbitrary $M$.

Use the following steps. At each enlargement, a symbol for an earlier chain also denotes its image under enlargement. Errors can be discarded only in the exceptional subcomplex at the current scale.

1. The zero-chain assertion of Section 3 gives $b\in C_1^{R_1}(FFF)$ with $\partial b=a$ up to error.
2. Project $b$ to $QFF$. Its boundary is an error since the projection kills $a$. By Section 3 this projection is a boundary up to error at scale $R_2$. Lift the filling two-chain to $FFF$ and subtract its boundary from $b$. The projection is then supported only on the exceptional subcomplex. Discard the one-chain coefficients there. By (3) the remaining chain lies in $UFF$, still with boundary $a$ up to error.
3. Repeat on the second factor by projecting to $UQF$. The last factor is still $F$. This gives $b\in C_1^{R_3}(UUF)$ with $\partial b=a$ up to error.
4. Project $b$ to $UUQ$, obtaining a one-chain $z$ whose boundary is an error. Include $z$ into $FUQ$ and use Section 3 to obtain a two-chain $e\in C_2^{R_4}(FUQ)$ with $\partial e=z$ up to error.
5. Project $e$ to $QUQ$ and include into $QFQ$. Its boundary is an error since the first projection kills $z$. Section 3 in degree two shows that at scale $R_5$ this image is supported in $\mathcal D_{L_5}$. By the inclusion $QUQ\hookrightarrow QFQ$ in each cell, the projection to $QUQ$ is supported there as well. Discard these exceptional cells of $e$, obtaining a two-chain in $UUQ$ by (3), with boundary $z$ up to error. Lift it to $UUF$ and subtract its boundary from $b$. Once more discard the exceptional cells of the resulting one-chain. It now belongs to $UUU$, and its boundary equals $a$ up to error.

When an inclusion of coefficient groups was used, a boundary equality away from exceptional cells descends through that inclusion by pointwise injectivity. This explains in particular the boundary assertion for the two-chain in $UUQ$ at the last step. None of these steps needs exactness of relative homology at the exceptional set itself.

## 5. Evaluation

By (1) every $U$ factor at scale $R_5$ can be evaluated on the corresponding input in $C$, since its physical coordinates are all in one ball of radius $R_5$. These evaluations commute with the maps to faces. Thus summing over the vertices evaluates every one-chain boundary in $UUU$ to zero, by the opposite signs at the two ends of each edge. A vertex error at scale $R_5$ uses only coordinates in $D$ and so also evaluates to zero on the inputs of (2). The initial zero-chain evaluates to $f$ on these inputs at every scale. This proves the lemma.

The use of a center complex is related to the [earlier tensor calculation for an eight-axis code](https://github.com/OpenRSI-Foundation/physics-commons/issues/13542). Here the local groups consist of **all** integer functions, their inclusions split before taking phase coefficients, and there is a single degree shift per independent argument. In dimension two the three shifts suffice with no scalar-field separation condition.

OpenAI Codex assisted with proof development and verification.

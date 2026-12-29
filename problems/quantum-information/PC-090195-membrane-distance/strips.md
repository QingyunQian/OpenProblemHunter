# PC-90195 · Bounded-cost elimination on a single thin strip

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This note uses the commuting-error convention of [the two-test construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/13057). Write $A,B,C$ for the three symmetric bit/check adjacencies on separate tensor factors, $P=A+C$, $Q=B+C$. A commuting error is a pair $(u,v)$ satisfying $Pu=Qv$. Its weight counts occupied sites in the union of the supports. A stabilizer adds $(Qw,Pw)$ for an odd-site vector $w$. A strip on axis $B$ means that the $B$ coordinates of **both** components lie in a specified set $J$.

## 1. An inverse bounded in expected Hamming weight

Suppose $B$ comes from a simple bipartite graph with degrees between $d$ and $D$ on its vertices, replacing each vertex by an equally sized binary block and each edge by an invertible block with the transposed block in the reverse direction. Use the number of nonzero blocks in each fixed coordinate of the other factors as weight for now. A vertex set $J$ includes all its block coordinates. Assume that every nonempty subset $L\subseteq J$ has a vertex $a$ of degree $d_a$ with at least $(1-\eta)d_a$ private neighbors outside $L$. These are vertices adjacent to $a$ and to no other member of $L$. Assume $\eta<1/2$ and that the maximum degree $\Delta_C$ of $C$ satisfies

$$
\gamma=(1-2\eta)d-\Delta_C>0.
$$

There is a distribution of linear maps $J_B$ taking values on the strip and satisfying

$$
J_B Q z=z \quad\text{on inputs supported on }J,
\qquad
\mathbb E|J_B y|\le \frac{|y|}{\gamma}
\quad\text{for every }y.
$$

Each map commutes with $A$ and $C$ and reverses check parity. All randomness is independent of the input.

**Proof.** Fix an elimination order by repeatedly removing one such vertex. At each step take a uniformly random private neighbor of the current vertex $a$, read its current data, and invert its incident block to assign a value $z_a$ at $a$. Update the data by subtracting $Q z_a$. On input $Qz$ with $z$ supported on the original set, the private neighbors have no remaining unknowns of their own and the procedure recovers the true value. On arbitrary inputs the assignments are linear, using only fixed block maps and the map $C$ in the other factors. By independence of the tensor factors these assignments commute with $A$ and $C$. Transferring data across an edge reverses parity, and the update restores the data parity.

For the cost estimate ignore all data at the private neighbors after the corresponding step. None can be used again, since they have no neighbor left in the decreasing set and are themselves outside it. Conditional on all earlier choices, the expected weight assigned at $a$ is the average data weight on the $p_a$ private neighbors, since an invertible block preserves whether a block is zero. The removed data thus have weight $p_a\,\mathbb E(|z_a|\mid\text{past})$. Updating the other data costs at most $(d_a-p_a+\Delta_C)|z_a|$. The conditional expected decrease in the remaining data weight is at least

$$
(2p_a-d_a-\Delta_C)\,\mathbb E(|z_a|\mid\text{past})
\ge \gamma\,\mathbb E(|z_a|\mid\text{past}).
$$

Summing over the elimination order proves the bound. In ordinary binary Hamming weight one may multiply the right side by the fixed block size. The same estimates also give $\mathbb E|QJ_B y|\le (D+\Delta_C)|y|/\gamma$ in block weight.

The socket graphs in Section 3 of the [first construction](https://github.com/QingyunQian/OpenProblemHunter/blob/19189c0d109b14ec495820d8750e3ca917b1f2b9/problems/quantum-information/PC-090195-two-tests/proof.md) admit such orders for all sets up to a fixed linear threshold. In the collision argument at most $5|L|$ sockets fail to be private outside neighbors, so at least one vertex has at most five bad sockets. Collapsing parallel edges does not destroy singleton hits. For each fixed $d$ one may also use the singleton bounds on each side to ensure that the degree after collapse is at least $d-1$. Taking the degree large compared with $\Delta_C$ yields $\gamma>0$.

## 2. Distance on one strip

Suppose a commuting error of weight $W$ is supported in the $B$ strip above. Take $w=J_Bu$. Then $Pw=J_B Pu=J_B Qv=v$. The gauge-equivalent error is $(u+Qw,0)$, a pure Pauli in the second direction. For at least one realization its weight is at most

$$
b\left(1+\frac{D+\Delta_C}{\gamma}\right) W ,
$$

where $b$ is the block size. In particular if the pure distance in the second direction is $\Omega(n^2)$, any nontrivial logical operator in this strip has weight $\Omega(n^2)$, with fixed graph and block parameters. The same proof works for a strip on axis $A$, exchanging the two directions. No assumption is made on the support along axis $C$.

## 3. Two intersecting strips

Suppose a commuting error is supported in the union of the strip on $I$ in axis $A$ and the strip on $J$ in axis $B$, both with the hypotheses of Section 1. Split it into two pairs $(u_I,v_I)$ and $(u_J,v_J)$ and write

$$
s=P u_I+Qv_I=P u_J+Qv_J.
$$

It is supported on $I^+\times J^+$ in the first two axes, where $I^+,J^+$ are the respective closed one-step neighborhoods. Set $w=J_A v_I+J_B u_J$. The new pair satisfies

$$
u'=J_A s+(1+QJ_B)u_J,\qquad
v'=(1+PJ_A)v_I+J_B s.
$$

Consequently $u'$ is supported on $J^+$ and $v'$ on $I^+$. The expected weight is $O(W)$ since $s$ has weight $O(W)$ and all degrees and block sizes are fixed. If $s=0$, the original two terms commute separately and the one-strip argument suffices. In general $Pu'=Qv'$ can still be nonzero on $I^+\times J^+$. The algebra gives no estimate for the cost of resolving this common syndrome. Thus Section 2 alone does not handle arbitrary unions of two strips.

## 4. Rank-one edge blocks

Sections 1–3 have a version with different input and output block sizes. Over a fixed finite field of characteristic two take a vertex $a$ of block dimension $r_a$ and incident nonzero column vectors $f_{a,e}$. The block on edge $e=ab$ from $a$ to $b$ is $\lambda_e f_{b,e}f_{a,e}^{\mathsf T}$ with $\lambda_e\ne0$, with the reverse block its transpose. Assume that for every nonzero vertex vector $z$ at least $m_a$ incident columns have $f_{a,e}^{\mathsf T} z\ne0$. At each elimination step suppose at most $b_a$ incident edges fail to be private outside the remaining set. The sufficient condition replacing $\gamma>0$ is

$$
\gamma_*=\min_a\left(\frac{m_a-b_a}{r_a}-b_a-\Delta_C\right)>0.
$$

At each elimination step choose an ordered basis of the local column space from the private neighbors. Draw the next column uniformly from the private ones outside the span of the previous choices. Until a basis is found at least $m_a-b_a$ candidates remain, by taking a nonzero vector annihilating the previous span. Therefore any given private neighbor is sampled with probability at most $r_a/(m_a-b_a)$. At a sampled neighbor read the scalar from its incoming rank-one block using a fixed linear functional taking $\lambda_e f_{b,e}$ to one. Invert the sampled basis to restore the vertex vector. An assigned output symbol can be nonzero only if at least one of the sampled inputs was nonzero.

Conditional on the preceding vertices, the expected assigned block weight is thus at most $r_a/(m_a-b_a)$ times the total weight at the current private neighbors. Discarding those independent data locations and paying at most $b_a+\Delta_C$ per assigned block for propagation shows $\mathbb E |J_B y|\le |y|/\gamma_*$. The maps still commute with $A,C$. If the other fast axis also has variable vertex dimensions one counts a whole tensor product of the two vertex spaces as one block at each $C$ coordinate. The same linear recovery applies to vectors with auxiliary coefficients, by acting on the chosen axis only. The number of binary entries per block is bounded for fixed dimensions.

For example, absolute private-neighbor losses $b_a\le 5$ work whenever $m_a\ge\delta d$, $r_a\le\rho d$, $d$ is sufficiently large and $\rho<\delta/(5+\Delta_C)$. This last requirement is a sufficient condition for this particular linear sampling argument. A fixed fractional loss bound $\eta d$ by itself does not give an absolute bound of five.

## 5. A related two-dimensional formulation

Suppose $u'$ is supported on $J^+$ and $v'$ on $I^+$. Pair the $B$ coordinate with an arbitrary $\ell_B\in\ker B$ and call the contractions $U,V$. Then

$$
(A+C)U=CV,\qquad
\operatorname{supp}_A V\subseteq I^+ .
$$

If $q_1$ of the three-dimensional error is nonzero and $B,C$ have separated nonzero spectra and semisimple zero, one can choose $\ell_B$ with nonzero projection of $U$ onto the $C$ kernel. Indeed the quotient by $B+C$ is dual to $\ker B\otimes\ker C$ in these hypotheses. The contraction costs at most the original number of occupied binary sites. Thus one sufficient input to a full crossing argument would be a quadratic weight lower bound in this two-dimensional problem, together with its axis-swapped counterpart and detection by $q_1,q_2$. The [main proof](endpoint.md) uses the joint control of both strips in Sections 4–6. It does not require a bound for this two-dimensional problem in isolation.

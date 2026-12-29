# A thin-strip reduction for XYZ products

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Working lemma for [PC-90195](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001). We use the two-component convention of [#13057](https://github.com/OpenRSI-Foundation/physics-commons/issues/13057). Put $P=A+C$, $Q=B+C$ on three different tensor factors. We study
$$
 Pu=Qv,\qquad (u,v)\sim(u+Qw,v+Pw)
$$
over a fixed field of characteristic two. Use even sites for errors and odd sites for $w$. All three adjacencies reverse parity. The lemma does not use any spectral hypothesis.

## Block assumptions

The first two factors use simple bipartite $d$-regular graphs of size proportional to $n$ with the following property for a fixed $\xi>0$:
$$
   d|X|-|N(X)|\le2|X|\qquad (|X|\le \xi n).                     \tag{1}
$$
Here and below the two partite sets are disjoint, so (1) suffices separately on each side. For such $X$ and arbitrary $Y$ one has $e(X,Y)\le |Y|+2|X|$ counting directed incidences from $X$. Also, fewer than or equal to $4|X|$ incidences land at nonsingleton neighbors.

An $A$ vertex $i$ has an $r_i$-dimensional vector space and a full-row-rank port matrix $F_i$ with columns $f_{ia}$ indexed by neighbors $a$. An edge $ia$ acts from $i$ to $a$ by $f_{ai} f_{ia}^{\mathsf T}$. Write $G_j,g_{jb}$ similarly for $B$. The codes $D_i=\operatorname{im}F_i^{\mathsf T}$ and $E_j=\operatorname{im}G_j^{\mathsf T}$ and their duals have distance at least $\delta d$. We use uniform product expansion $\rho>0$ for each of
$$
     (D_i,E_j),\qquad (D_i,E_j^\perp),\qquad (D_i^\perp,E_j).
$$
This means a matrix $M$ in the sum of the column code of the first constituent and row code of the second admits a decomposition into those two spaces with at most $|M|/(\rho d)$ nonzero columns and rows in total. All weights here count nonzero field symbols. We can and do take $\rho,\delta\le1$. The third factor is any symmetric matrix of maximum degree $\Delta$ in the scalar coordinates $c$.

Count each occupied $(i,j,c)$ as one block. Put $W=|u|+|v|$ in this metric. Constants below are independent of $n$. For fixed $\rho,\delta,\Delta$, take $d$ sufficiently large and fixed. Then for some constants $c_0,C_0>0$ the following holds.

**Lemma.** If $W\le c_0 n^2$, the commuting error can be brought by a stabilizer to weight at most $C_0 W$, with both components supported on the union of strips
$$
  (I\times V_B\times V_C)\ \cup\ (V_A\times J\times V_C),
  \qquad |I|+|J|\le C_0 W/n.
$$

## 1. Exceptional sets and the retained rectangle

During the reduction mark as touched every block used in the initial error or in any added stabilizer, including the union of the individual contributions before cancellation. A seed on either of the first two axes is a vertex appearing in more than $\xi n$ touched blocks. There are at most $2 T/(\xi n)$ seeds together after $T$ touched blocks.

Choose constants $0<\gamma<\tau$ and $\eta>0$ as specified below. Start with the seed set on axis $A$ and repeatedly adjoin to it any vertex with more than $\gamma d$ neighbors in its closed neighborhood. Denote the growing set by $S$, its closed neighborhood by $S^+$, and the seed set at the start by $S_0$. At all times when $|S|\le\xi n$,
$$
  (d-2)|S|\le |S^+|
       \le (d+1)|S|-\gamma d(|S|-|S_0|).
$$
Thus $|S|\le 2|S_0|$ for $\gamma d\ge6$. The same construction applies on $B$, yielding $T_B,T_B^+$. Grow the previous sets monotonically on later rounds, adding new seeds as necessary. The estimate still applies with the total seed sets, by charging each non-seed addition at its time of insertion. The bounds below guarantee that no set ever reaches the size cutoff, taking $c_0$ small enough. Write
$$
   A_0=V_A\setminus S,\quad A_1=V_A\setminus S^+,\qquad
   B_0=V_B\setminus T_B,\quad B_1=V_B\setminus T_B^+.
$$
Retain only $u$ on $A_0\times B_1$ and $v$ on $A_1\times B_0$, throughout $V_C$. The equation on $A_1\times B_1$ uses only retained sources, since every neighbor of a vertex in $A_1$ belongs to $A_0$, and similarly for $B$. Each allowed $A_0$ source loses at most $\gamma d$ neighbors outside $A_1$ and similarly for $B_0$. The supports in any retained row or column have at most $\xi n$ blocks, even when counted across all $c$. Denote the current sum of retained weights by $L$.

## 2. Local decompositions of typical sources

Work with a fixed $c$ except when summing bounds. A target $(a,b,c)$ in the retained equation is good when

* the numbers of occupied $u(i,b,c)$ with $i\sim a$ and of occupied $v(a,j,c)$ with $j\sim b$ are both at most $\eta d$,
* no occupied $u$ or $v$ sends any $C$ contribution to this target.

Other targets in that equation are bad. There are at most $(\Delta+4/(\eta d))L$ bad targets summed over $c$, using (1) in each thin line for the first condition and taking $\eta d\ge 2$. By $e(X,Y)\le |Y|+2|X|$ on each such line, the total number of incidences from retained occupied sources to bad targets is at most
$$
    (2\Delta+8/(\eta d)+2)L .
$$
Call a retained occupied $u$ source typical when at most $\tau d$ incident targets are bad or missing, and use the analogous rule for $v$. At most $\epsilon_d L$ sources are atypical, where
$$
     \epsilon_d=\frac{2\Delta+8/(\eta d)+2}{(\tau-\gamma)d}.
$$

At a good target, suppressing $c$, the equation is
$$
 \sum_i f_{ai}( f_{ia}^{\mathsf T}u_{ib})
      = \sum_j (v_{aj}g_{jb})g_{bj}^{\mathsf T}.
$$
Restrict sums to occupied sources. Their incident columns at $a,b$ are separately independent for $\eta<\delta$. Hence there are unique $m_{ij}(a,b)$ satisfying
$$
  f_{ia}^{\mathsf T}u_{ib}=\sum_j m_{ij}(a,b)g_{bj}^{\mathsf T},
  \qquad v_{aj}g_{jb}=\sum_i f_{ai}m_{ij}(a,b).
$$
Indeed, the common matrix is in the tensor product of the two column spans. Extend the coefficient array by zero for missing sources.

For a typical $u_{ib}$ make a $d$ by $d$ matrix $M$ with row indices $a\sim i$ and columns $j\sim b$. Use the coefficients above on good rows, filling each remaining row arbitrarily so that
$$
                 M G_b^{\mathsf T}= F_i^{\mathsf T}u_{ib}.
$$
This is possible by the rank condition on $G_b$. The weight of $M$ is at most $(\eta+\tau)d^2$. It belongs to the sum for $(D_i,E_b^\perp)$, by choosing $R_b G_b^{\mathsf T}=I$ and writing $M=F_i^{\mathsf T}u_{ib}R_b+(M-F_i^{\mathsf T}u_{ib}R_b)$. Product expansion writes it as $M=L_{ib}+R$ with columns of $L_{ib}$ in $D_i$ and rows of $R$ in $E_b^\perp$, using at most $(\eta+\tau)d/\rho$ nonzero columns and rows. A good row of $R$ has weight at most $(\eta+(\eta+\tau)/\rho)d<\delta d$, so vanishes. Thus $L_{ib}$ agrees with all the good rows and still realizes $u_{ib}$. A nonzero column of $L_{ib}$ at $j$ is called a column fragment. It has at least $(\delta-\tau)d$ nonzero entries at good targets, all requiring $v_{aj}\ne0$ at those distinct $a$.

The transposed argument for typical $v_{aj}$ uses $(D_a^\perp,E_j)$ and gives row fragments indexed by $i\sim a$, each requiring at least $(\delta-\tau)d$ occupied $u_{ib}$ at different $b\sim j$. For atypical or absent sources take all their fragments zero.

## 3. Matching the fragments

A center $(i,j,c)\in A_0\times B_0\times V_C$ is $v$-heavy if at least $\delta d/2$ of the $v_{aj}$ over $a\sim i$ are retained and occupied. Define $u$-heavy symmetrically. Every column fragment uses a $v$-heavy center and every row fragment a $u$-heavy one, assuming $\tau<\delta/2$. The number of heavy centers, counting both kinds, is at most $8L/(\delta d)$ by (1) on thin lines. Each kind contributes at most $d$ fragments per center, so there are at most $8L/\delta$ fragments altogether.

At each center make matrices $L_{ij},R_{ij}$ indexed by $a\sim i,b\sim j$. In the first place the column fragment from each $u_{ib}$ and in the second the row fragment from each $v_{aj}$, filling missing fragments with zeros. On good targets both agree with $m_{ij}$ if the associated sources are typical or absent. On other targets any discrepancy is charged to an incident fragment. This costs at most $\tau d$ per fragment by typicality, including missing targets. On good targets a discrepancy can only involve an atypical source. For example a nonzero column entry with an atypical $v_{aj}$ requires the edge $ai$ to a $v$-heavy center $(i,j,c)$. For fixed $j,c$, apply (1) with the heavy centers as $X$ and the atypical positions as $Y$. The centers are small enough by the same heavy-center estimate on this line. Each such incidence costs at most $d$ choices of $b$. Counting both kinds gives
$$
    \sum_{i,j,c}|L_{ij}+R_{ij}|
    \le d L\left(8\tau/\delta+\epsilon_d+16/(\delta d)\right).
$$
Product expansion for $(D_i,E_j)$ now gives a tensor $F_i^{\mathsf T} w_{ijc} G_j$ at each center differing from the first matrix in a total of at most $s$ columns and from the second in at most the remaining budget of $s$ rows, with
$$
              s=\rho^{-1}\big(8\tau/\delta+\epsilon_d+16/(\delta d)\big)L .
$$
Indeed decompose $L_{ij}+R_{ij}$ in the sum code and add each constituent to the corresponding matrix. The two adjusted matrices are equal and in the intersection. A nonzero tensor has at least $\delta d$ nonzero columns, so
$$
                |w|\le(8L/\delta+s)/(\delta d).
$$
A nonzero tensor is needed only at a center supporting some fragment and hence of odd parity. Applying the stabilizer $(Qw,Pw)$ cancels every typical retained source except at the discrepant columns or rows and the separate $Cw$ contributions. For the first component this follows by multiplying the column fragments back by the incident $g_{bj}^{\mathsf T}$, then using injectivity of $F_i^{\mathsf T}$. The second component is symmetric. Each discrepant column or row can affect at most one source block. Atypical sources add at most their original count. Thus the retained weight after this move is bounded by
$$
                  s+\epsilon_d L+2\Delta |w|.
$$

## 4. Iteration

First choose $\eta,\tau$ positive sufficiently small that $\eta+(\eta+\tau)/\rho<\delta$, $\tau<\delta/2$ and $8\tau/(\rho\delta)<1/8$. Take $\gamma=\tau/2$. Then take $d$ large enough for all the above estimates and for the last retained weight to be at most $L/2$. At most $2(d+\Delta)|w|=O(L)$ new blocks are touched before the next closure. The retained rectangle only shrinks, so the sum of all $L$ is at most $2W$. Hence the total number of touched sites is at most $C W$ for a constant independent of $n$. Taking $c_0$ sufficiently small ensures that every closure stays below its cutoff. At termination the complements of $A_1,B_1$ give the asserted two strips. This proves the lemma.

**Use in the proof.** Eliminating a single strip by [bounded expected-cost inverses](strips.md) can leave a common syndrome on the intersection of the two strips. Sections 3–6 of the [main proof](endpoint.md) handle the intersection.

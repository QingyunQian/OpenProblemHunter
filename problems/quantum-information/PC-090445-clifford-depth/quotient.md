# A distance bound for CSS codes from two feedforward circuits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result for [PC-90445](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533).** There is a natural way to represent a classical circuit and a second circuit on its check variables by sparse commuting CSS checks. It allows the source data to be defined modulo a classical subspace. We prove that with bounded weights the resulting codes have sublinear distance at **any depth**. At logarithmic depth the bound improves to $O(N/\log\log N)$. We allow irregular circuit graphs, long connections and arbitrary dimensions at the vertices. The obstruction uses a local consequence of CSS commutation and two ways of deleting edges. It does not cover general Clifford encoders.

## 1. The construction

Work over $\mathbb F_2$. At vertex $i$ of a directed acyclic graph let $V_i,W_i$ be binary coordinate spaces and $A_i:W_i\to V_i$ linear. Put $V=\bigoplus_i V_i$, $W=\bigoplus_i W_i$, and $A=\bigoplus_i A_i$. Let $0$ be a distinguished source. A subscript $+$ denotes the sum away from $0$. Let
$$
 F=I+D,\qquad G=I+E
$$
be two square circuit matrices on $V,W$, respectively, with off-diagonal blocks $D_{ij},E_{ij}$ allowed only on edges $j\to i$. The graph is the union of their supports. Require
$$
         FA=AG,\qquad\text{equivalently}\qquad
         D_{ij} A_j=A_i E_{ij}\quad\text{on each edge}.
 \tag{1}
$$
The inverses are obtained by substitution in topological order. Write $B:V\to V_+$ for the rows of $F$ away from the source and $J:W\to W_+$ for the corresponding rows of $G$.

Use $N=\dim V+\dim W_+$ physical qubits and checks
$$
          H_X=[A^T\ J^T],\qquad H_Z=[B\ A_+] .
 \tag{2}
$$
They commute by $BA=A_+J$. If $A$ is injective, both check matrices have full row rank and the dimension is $\dim V_0-\dim W_0$. We will only need that $\operatorname{im} A_0\ne V_0$, and all the estimates hold for noninjective $A_i$ as well. Bounded row and column weights in the displayed checks give bounded weights for $D,E$.

The motivation is that one can compute a trajectory on the quotient spaces $V_i/\operatorname{im}A_i$. For $x\in V_0$ the trajectory is the class, at each vertex, of $v=F^{-1}I_0x$, with $I_0$ the source insertion. Equation (1) makes it independent of the representative of $[x]$. A corresponding nontrivial $X$ logical is $(v,0)$ whenever $x\notin\operatorname{im} A_0$, because $Bv=0$ and no $X$ stabilizer can have that source value. In fact every $X$ logical has this form after multiplying by stabilizers $(Au,Ju)$. One first clears the $W_+$ register by triangularity of $G$ and then uses $Bv=0$. If $x=A_0u_0$, (1) shows that $(v,0)$ is a stabilizer. In particular the dimension is $\dim V_0-\operatorname{rank}A_0$ also in the noninjective case.

When an efficient source encoding is available, the full code has an efficient encoder. To see this, suppose the source qubits admit the isometry from a logical basis to uniform superpositions on cosets of $\operatorname{im} A_0$. Initialize $V_+$ in zero and the $W_+$ qubits in plus states. Apply $F^{-1}$ on $V$, then add $A_+ w$ into $V_+$ controlled by the $W_+$ register $w$, and finally apply the nonsource principal block of $G$ on $W_+$. Source variation gives $X$ stabilizers $(Au,0)$ with $Ju=0$ by (1). The $W_+$ variation gives the stabilizers with $u_0=0$. They generate all $X$ stabilizers and the result has zero $Z$ syndrome, as required. With bounded weights, the added circuits have size $O(N)$ and depth $O(H+1)$ for longest directed path length $H$. For substitution, compute each target layer from its predecessors and schedule the bounded incidences in constantly many disjoint matchings. For the forward matrix on $W_+$ use reversed topological order so that each control still has its original value. No source encoder assumption is used in the obstruction.

## 2. Local removal of an edge

Fix a source coordinate unit $x\notin\operatorname{im} A_0$ and put $v=F^{-1}I_0x$. Such a unit exists since $\operatorname{im} A_0$ is a proper subspace. For a binary matrix $T$ write $\|T\|_0$ for its number of nonzero entries.

**Edge lemma.** Whenever $\|D_{ij}\|_0<d_Z$,
$$
                D_{ij}v_j\in\operatorname{im}(D_{ij}A_j)
                             =\operatorname{im}(A_i E_{ij}).
 \tag{3}
$$
This is still true with $v_j$ replaced by $v_j+A_j u_j$ for any $u_j$.

**Proof.** Let $p$ be orthogonal to $\operatorname{im}(D_{ij}A_j)$. The $Z$ operator with $D_{ij}^T p$ at $V_j$ and zero elsewhere commutes with $H_X$, since $A_j^T D_{ij}^T p=0$. Its weight is at most $\|D_{ij}\|_0$, so it is a $Z$ stabilizer. Its pairing with $(v,0)$ vanishes. Thus $p^T D_{ij}v_j=0$ for every such $p$, proving (3) by double orthogonality. The final assertion follows by linearity. $\square$

One consequence is that on every edge with $\|D_{ij}\|_0<d_Z$ the **quotient value** transmitted from the chosen source is zero. We also need to account for the physical cost of choosing new representatives at different vertices.

## 3. Simultaneous removal

Fix a set $S$ of edges of total weight
$$
       w(S)=\sum_{(j\to i)\in S}(\|D_{ij}\|_0+\|E_{ij}\|_0)<d_Z .
$$
Write $h$ for the longest path length in the graph after deleting $S$, and $\Delta$ for the maximum column weight of $D$. Then
$$
                 d_X\le w(S)+\sum_{a=0}^{h}\Delta^a .
 \tag{4}
$$

To see this, set $u_0=0$ and proceed in topological order. At vertex $i$ the predecessor values $u_j$ and $v'_j=v_j+A_j u_j$ are known. For each removed incoming edge choose $c_{ij}\in\operatorname{im} E_{ij}$ with
$$
                   A_i c_{ij}=D_{ij} v'_j .
$$
This is possible by (3) and $|c_{ij}|\le\|E_{ij}\|_0$ because only nonempty rows of $E_{ij}$ can contribute. Set
$$
 u_i=\sum_{j\to i} E_{ij}u_j+
                \sum_{(j\to i)\in S} c_{ij},\qquad v'_i=v_i+A_i u_i .
$$
Multiplication by the $X$ stabilizer $(Au,Ju)$ yields the logical $(v',Ju)$ with $|Ju|\le w(S)$. By (1) and the choice of $c_{ij}$,
$$
                v'_i=\sum_{(j\to i)\notin S} D_{ij}v'_j
                \qquad (i\ne 0),
$$
and $v'_0=x$. The remaining trajectory is obtained by summing the first $h+1$ powers, starting at the identity, of the surviving off-diagonal matrix on one coordinate unit. Its weight is at most the geometric sum in (4). This proves the bound. Neither $u_j$ nor a preimage of $c_{ij}$ has to be sparse.

## 4. A weighted depth reduction

We use the classical binary-label argument from circuit depth reduction, described for example in [these lecture notes on Valiant's method](https://www.cs.toronto.edu/~toni/Courses/PvsNP/Lectures/lecture9.pdf#page=2). Below the cost of a color is the sum of the weights of its edges.

Let $T=w(\text{all edges})$ and $p=\lceil\log_2(H+1)\rceil$ for $H\ge1$. Label a vertex by the longest path length ending there, written with $p$ binary digits. Each edge goes to a strictly larger label. Give the edge the color of the most significant bit where its endpoint labels differ. For any $1\le b\le p$, deleting the $b$ cheapest colors costs at most $bT/p$. On every surviving edge the labels still increase strictly after erasing those $b$ bits. Consequently the remaining longest path length is at most $2^{p-b}-1$. This argument counts matrix entries in each color and allows unbounded numbers of neighbors at the level of entire blocks.

With $L=\max(2,1+\Delta)$, (4) therefore gives the explicit implication
$$
          \frac{bT}{p}<d_Z
          \quad\Longrightarrow\quad
          d_X\le \frac{bT}{p}+L^{2^{p-b}} .
 \tag{5}
$$
Without deleting edges we also have $d_X\le L^{H+1}$.

For $T=O(N)$ and bounded $L$, let $H=O(\log N)$ and $d_Z=\Omega(N)$. If $H+1\le (\log_L N)/2$, no deletion is needed to obtain $d_X\le\sqrt N$. Otherwise $p=\Theta(\log\log N)$, and a fixed $b$ chosen sufficiently large makes $2^{p-b}\le(\log_L N)/2$. For large enough $N$ the premise in (5) holds. Thus $d_X=O(N/\log\log N)$.

More generally, if $d_X,d_Z\ge\delta N$, $T\le C N$ with $C>0$, and $L$ stays bounded, fix $0<\alpha<\min(1,\delta/(2C))$. Take $b=\lfloor\alpha p\rfloor$. As $H$ must diverge, this is positive for large $N$. Equation (5) forces $2^{p-b}=\Omega(\log N)$, so
$$
                  H=\Omega\!\left((\log N)^{1/(1-\alpha)}\right).
$$
This is a depth bound on the two feedforward graphs in (1). It is not a depth bound on arbitrary Clifford circuits preparing (2).

## 5. An obstruction independent of depth

The preceding argument can be adapted to charge only removed edges that carry a nonzero input. Order the edges by their weights $\|D_{ij}\|_0+\|E_{ij}\|_0$ in nonincreasing order, denoted by $a_1,a_2,\ldots$, padded with zeros. For any nonnegative integer $m$,
$$
          d=\min(d_X,d_Z)
          \ \le\ L^{m+1}+\sum_{i=m+1}^{m+L^{m+2}}a_i .
 \tag{6}
$$
Keep the first $m$ edges only. The trajectory $v'$ in this smaller graph from the chosen unit has weight at most $L^{m+1}$, since every path uses at most $m$ edges. Call an omitted edge active if $D_{ij}v'_j\ne0$. There are at most $\Delta |v'|\le L^{m+2}$ active omitted edges by the column bound, so their total weight is bounded by the sum in (6). If this sum is at least $d_Z$, (6) already follows. Otherwise restore every inactive omitted edge. The same $v'$ still solves the resulting feedforward equations and is the unique trajectory, since each restored contribution is zero. Now delete just the active omitted edges from the full graph. Their total weight is less than $d_Z$. Section 3 constructs the logical with first component exactly $v'$ and second component of weight at most their total weight. This proves (6), without bounding the depth after restoring the inactive edges.

Set $m_0=0$ and $m_{j+1}=m_j+L^{m_j+2}$. For every positive integer $s$ the $s$ sums in (6) with $m=m_0,\ldots,m_{s-1}$ use disjoint index intervals of total weight at most $T$. Therefore
$$
              d\le L^{m_{s-1}+1}+T/s .
 \tag{7}
$$
For bounded $L$ and $T=O(N)$, first take the limsup of $d/N$ at fixed $s$, then let $s$ diverge. We get $d=o(N)$ without any condition on $H$. In fact (7) gives $d=O(N/\log^* N)$, with iterated logarithm to base two. For a fixed integer upper bound on $L$ use that same bound throughout (6)–(7). Choose $s$ maximal with $L^{m_{s-1}+1}\le\sqrt N$. For large $m$ the recurrence satisfies $m+L^{m+2}\le2^{2^m}$, hence $\log^* m_s\le 2s+O_L(1)$. Maximality implies $N<L^{2m_s+2}\le 2^{2^{m_s}}$ for large $N$, so $s=\Omega(\log^* N)$ as claimed.

## 6. Scope

If the graph consists of consecutive layers with no skipped levels, one can instead delete the cheapest residue class of incoming layer indices modulo $s$. The weight is at most $T/s$ and the remaining path length is less than $s$. Taking $s$ of order $(\log_L N)/2$ gives $d_X=O(N/\log N)$ for linear $d_Z$, even without a prior bound on $H$.

The edge lemma uses the physical availability of $V_j$ and the block-diagonal form of $A$ in (2). In a general Clifford encoding circuit an intermediate Pauli must still be propagated to the output, which can greatly increase its weight. The same argument cannot simply declare it a stabilizer. A full answer for [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445) needs additional ideas.

## 7. Finite checks

The [verifier](check_quotient.py) uses the incidence matrix of a path on $b$ vertices with an additional independent gauge coordinate at each block. Consecutive edges transmit the first $b$ coordinates. Each shortcut transmits one of these into the extra coordinate only. The local identity (1) is checked exactly. For each subset of shortcuts and every source unit on the path, the test constructs the corrections in Section 3 and checks the resulting trajectory and cost.

Here $d_Z=b$. The source word consisting of ones on the path and zero on the extra coordinate is a nontrivial $Z$ logical. Conversely, for a $Z$ normalizer $(p,q)$ eliminate the nonsource part of $p$ by $Z$ stabilizers using the triangular nonsource block of $B$. Then $q=0$ by the nonsource equations of $A^Tp=J^Tq$. The surviving source word is $I_0^T F^{-T}p$, as is seen by pairing with the full trajectories. A nontrivial such word has weight $b$, since it belongs to $\ker A_0^T$. Every row of the trajectory matrix has at most one nonzero entry in these examples, so $|p|\ge b$. The first consecutive edge, of weight $b$ on the $D$ side, fails (3) for a path unit. This illustrates the need for the strict weight comparison in the lemma.

Use Python 3.10 or newer with assertions enabled and run `python3 -B -Werror check_quotient.py`. The [recorded output](quotient_checks.txt) covers $b=5,7,9$. These are finite algebra checks and have no role in the asymptotic proof.

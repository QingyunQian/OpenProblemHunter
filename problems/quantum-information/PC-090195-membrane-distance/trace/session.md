# PC-90195 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

One strip, crossing strips, the exponent loss, and the endpoint. The circuit test initially failed its nonvacuity check. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13284) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/96b5f84dcba524a25a60bd4edc18f3d51ef9197a/problems/quantum-information/PC-090195-membrane-distance) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T04:08:52Z to 2026-12-29T16:50:04Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

The intermediate assembly still loses an exponent. Compare the later endpoint draft and its continuation. The first failing circuit test, its change and both successful outputs are retained. Earlier notes in [the timeline](README.md) give more clock context. The record does not cover all parallel checks.

- [01 · Research assistant message](#event-01)
- [02 · File add · strips.md](#event-02)
- [03 · File update · strips.md](#event-03)
- [04 · File add · check_strips.py](#event-04)
- [05 · File update · check_strips.py](#event-05)
- [06 · Command and output](#event-06)
- [07 · Command and output](#event-07)
- [08 · File update · strips.md](#event-08)
- [09 · Research assistant message](#event-09)
- [10 · Web · search](#event-10)
- [11 · Web · findInPage](#event-11)
- [12 · File add · thin.md](#event-12)
- [13 · File add · krylov.md](#event-13)
- [14 · File update · krylov.md](#event-14)
- [15 · File add · assembly.md](#event-15)
- [16 · Research assistant message](#event-16)
- [17 · Coordinating assistant message](#event-17)
- [18 · File add · circuit.md](#event-18)
- [19 · Research assistant message](#event-19)
- [20 · File add · endpoint.md](#event-20)
- [21 · File update · endpoint.md](#event-21)
- [22 · File update · endpoint.md](#event-22)
- [23 · File add · check_endpoint.py](#event-23)
- [24 · Command and output](#event-24)
- [25 · Coordinating assistant message](#event-25)
- [26 · File add · check_circuit.py](#event-26)
- [27 · Command and output · 05:36:12–05:36:21 UTC](#event-27)
- [28 · File update · check_circuit.py](#event-28)
- [29 · Command and output · 05:37:08–05:37:14 UTC](#event-29)
- [30 · Command and output · 05:40:33–05:40:42 UTC](#event-30)

## Event 01

**Research assistant message**

message

~~~~~text
第八轮我会先研究混合 Pauli 逻辑算符能否规约为纯逻辑算符，并检查这种规约对重量的影响。新材料会单独放在第八轮目录。
~~~~~

## Event 02

**File add · strips.md**

patch

~~~~~text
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

The socket graphs in Section 3 of the [first construction](../../../2026-12-28-qec-status/round7/xyz/proof.md) admit such orders for all sets up to a fixed linear threshold. In the collision argument at most $5|L|$ sockets fail to be private outside neighbors, so at least one vertex has at most five bad sockets. Collapsing parallel edges does not destroy singleton hits. For each fixed $d$ one may also use the singleton bounds on each side to ensure that the degree after collapse is at least $d-1$. Taking the degree large compared with $\Delta_C$ yields $\gamma>0$.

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
~~~~~

## Event 03

**File update · strips.md**

patch

~~~~~text
@@ -36,3 +36,3 @@
 
-The socket graphs in Section 3 of the [first construction](../../../2026-12-28-qec-status/round7/xyz/proof.md) admit such orders for all sets up to a fixed linear threshold. In the collision argument at most $5|L|$ sockets fail to be private outside neighbors, so at least one vertex has at most five bad sockets. Collapsing parallel edges does not destroy singleton hits. For each fixed $d$ one may also use the singleton bounds on each side to ensure that the degree after collapse is at least $d-1$. Taking the degree large compared with $\Delta_C$ yields $\gamma>0$.
+The socket graphs in Section 3 of the [first construction](../../round7/xyz/proof.md) admit such orders for all sets up to a fixed linear threshold. In the collision argument at most $5|L|$ sockets fail to be private outside neighbors, so at least one vertex has at most five bad sockets. Collapsing parallel edges does not destroy singleton hits. For each fixed $d$ one may also use the singleton bounds on each side to ensure that the degree after collapse is at least $d-1$. Taking the degree large compared with $\Delta_C$ yields $\gamma>0$.
~~~~~

## Event 04

**File add · check_strips.py**

patch

~~~~~text
"""Exact distribution check for the rank-one variant in strips.md.

Three unknown vertices each have 24 incident nonzero binary columns of
dimension two. Every pair shares one outside neighbor. There is also a
single edge among the unknowns to exercise propagation through the C shift.
All linear maps are represented by tuples of packed row bitmasks.
"""

from fractions import Fraction
from itertools import product


def xor(items):
    value = 0
    for item in items:
        value ^= item
    return value


def evaluate(rows, x):
    return sum(((x & r).bit_count() & 1) << i for i, r in enumerate(rows))


def one_step(columns, private, data, index):
    """Enumerate recovery maps and their exact sequential probabilities."""
    for a in private:
        seconds = [b for b in private if columns[a] != columns[b]]
        coeff = Fraction(1, len(private) * len(seconds))
        for b in seconds:
            left = data[index[a]]
            right = data[index[b]]
            inv = {columns[a]: left, columns[b]: right,
                   columns[a] ^ columns[b]: left ^ right}
            yield (inv[1], inv[2]), coeff


def row_dot(rows, vector):
    return xor(row for i, row in enumerate(rows) if vector >> i & 1)


def main():
    # Two unknowns on the same side. Each has 24 incident edges, one shared.
    # Use opposite-side vertices of dimension one. The shared neighbor stays
    # private for the second step after removing the first unknown.
    columns = [1, 2, 3] * 8
    edges = [list(range(24)), list(range(23, 47))]
    data = [1 << i for i in range(47)]
    supports = []
    for p, cols in enumerate(edges):
        supports.extend(sum(1 << e for j, e in enumerate(cols) if columns[j] >> k & 1)
                        for k in range(2))
    expected_cost = [Fraction(0)] * 47
    total = Fraction(0)
    count = 0
    for first, p_first in one_step(columns, range(23), data, edges[0]):
        updated = data.copy()
        updated[23] ^= row_dot(first, columns[23])
        for second, p_second in one_step(columns, range(24), updated, edges[1]):
            count += 1
            p = p_first * p_second
            total += p
            inverse = first + second
            for k, support in enumerate(supports):
                assert evaluate(inverse, support) == 1 << k
            for row in (first, second):
                mask = row[0] | row[1]
                for j in range(47):
                    if mask >> j & 1:
                        expected_cost[j] += p
    assert total == 1
    # With an optional C shift of degree one, applying the left inverse
    # ignores shifted data on the unknown vertices in this example.
    min_code_weight = min(sum((j & x).bit_count() % 2 for j in columns)
                          for x in (1, 2, 3))
    gamma = Fraction(min_code_weight - 1, 2) - 1 - 1
    assert max(expected_cost) <= 1 / gamma
    print("Rank-one inverse maps:", count)
    print("Total probability:", total)
    print("Maximum mean block cost per single input:", max(expected_cost))
    print("Proved upper bound per single input:", 1 / gamma)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
~~~~~

## Event 05

**File update · check_strips.py**

patch

~~~~~text
@@ -2,5 +2,5 @@
 
-Three unknown vertices each have 24 incident nonzero binary columns of
-dimension two. Every pair shares one outside neighbor. There is also a
-single edge among the unknowns to exercise propagation through the C shift.
+Two unknown vertices each have 24 incident nonzero binary columns of
+dimension two and share one outside neighbor. The shared incidence
+exercises propagation of the first solution into the second recovery.
 All linear maps are represented by tuples of packed row bitmasks.
@@ -9,3 +9,2 @@
 from fractions import Fraction
-from itertools import product
 
@@ -48,3 +47,3 @@
     supports = []
-    for p, cols in enumerate(edges):
+    for cols in edges:
         supports.extend(sum(1 << e for j, e in enumerate(cols) if columns[j] >> k & 1)
~~~~~

## Event 06

**Command and output**

command

~~~~~text
nice -n 19 python3 -IBS - < check_strips.py > strips_checks.txt
~~~~~

## Event 07

**Command and output**

command

~~~~~text
cat strips_checks.txt
~~~~~

output

~~~~~text
Rank-one inverse maps: 135168
Total probability: 1
Maximum mean block cost per single input: 403/4140
Proved upper bound per single input: 2/11
~~~~~

## Event 08

**File update · strips.md**

patch

~~~~~text
@@ -64 +64,26 @@
 Consequently $u'$ is supported on $J^+$ and $v'$ on $I^+$. The expected weight is $O(W)$ since $s$ has weight $O(W)$ and all degrees and block sizes are fixed. If $s=0$, the original two terms commute separately and the one-strip argument suffices. In general $Pu'=Qv'$ can still be nonzero on $I^+\times J^+$. The algebra gives no estimate for the cost of resolving this common syndrome. Thus Section 2 alone does not handle arbitrary unions of two strips.
+
+## 4. Rank-one edge blocks
+
+Sections 1–3 have a version with different input and output block sizes. Over a fixed finite field of characteristic two take a vertex $a$ of block dimension $r_a$ and incident nonzero column vectors $f_{a,e}$. The block on edge $e=ab$ from $a$ to $b$ is $\lambda_e f_{b,e}f_{a,e}^{\mathsf T}$ with $\lambda_e\ne0$, with the reverse block its transpose. Assume that for every nonzero vertex vector $z$ at least $m_a$ incident columns have $f_{a,e}^{\mathsf T} z\ne0$. At each elimination step suppose at most $b_a$ incident edges fail to be private outside the remaining set. The sufficient condition replacing $\gamma>0$ is
+
+$$
+\gamma_*=\min_a\left(\frac{m_a-b_a}{r_a}-b_a-\Delta_C\right)>0.
+$$
+
+At each elimination step choose an ordered basis of the local column space from the private neighbors. Draw the next column uniformly from the private ones outside the span of the previous choices. Until a basis is found at least $m_a-b_a$ candidates remain, by taking a nonzero vector annihilating the previous span. Therefore any given private neighbor is sampled with probability at most $r_a/(m_a-b_a)$. At a sampled neighbor read the scalar from its incoming rank-one block using a fixed linear functional taking $\lambda_e f_{b,e}$ to one. Invert the sampled basis to restore the vertex vector. An assigned output symbol can be nonzero only if at least one of the sampled inputs was nonzero.
+
+Conditional on the preceding vertices, the expected assigned block weight is thus at most $r_a/(m_a-b_a)$ times the total weight at the current private neighbors. Discarding those independent data locations and paying at most $b_a+\Delta_C$ per assigned block for propagation shows $\mathbb E |J_B y|\le |y|/\gamma_*$. The maps still commute with $A,C$. If the other fast axis also has variable vertex dimensions one counts a whole tensor product of the two vertex spaces as one block at each $C$ coordinate. The same linear recovery applies to vectors with auxiliary coefficients, by acting on the chosen axis only. The number of binary entries per block is bounded for fixed dimensions.
+
+For example, absolute private-neighbor losses $b_a\le 5$ work whenever $m_a\ge\delta d$, $r_a\le\rho d$, $d$ is sufficiently large and $\rho<\delta/(5+\Delta_C)$. This last requirement is a sufficient condition for this particular linear sampling argument. A fixed fractional loss bound $\eta d$ by itself does not give an absolute bound of five.
+
+## 5. The two-dimensional question left by the crossing
+
+Suppose $u'$ is supported on $J^+$ and $v'$ on $I^+$. Pair the $B$ coordinate with an arbitrary $\ell_B\in\ker B$ and call the contractions $U,V$. Then
+
+$$
+(A+C)U=CV,\qquad
+\operatorname{supp}_A V\subseteq I^+ .
+$$
+
+If $q_1$ of the three-dimensional error is nonzero and $B,C$ have separated nonzero spectra and semisimple zero, one can choose $\ell_B$ with nonzero projection of $U$ onto the $C$ kernel. Indeed the quotient by $B+C$ is dual to $\ker B\otimes\ker C$ in these hypotheses. The contraction costs at most the original number of occupied binary sites. Thus one sufficient input to a full crossing argument would be a quadratic weight lower bound in this two-dimensional problem, together with its axis-swapped counterpart and detection by $q_1,q_2$. The proof of the one-strip estimate does not yield such an input.
~~~~~

## Event 09

**Research assistant message**

message

~~~~~text
第八轮已经证明，若错误完全落在一条足够窄的坐标带内，就能把它化成纯 Pauli 代表，重量只增加常数倍。远程穷举的 135,168 个小型逆映射都通过了检查。两条带相交时，共同综合征仍可能非零，我正在处理这一项。
~~~~~

## Event 10

**Web · search**

query

~~~~~text
Kalachev Panteleev "product expansion" random linear codes rate arbitrary two q theorem arxiv
~~~~~

## Event 11

**Web · findInPage**

query

~~~~~text
'Theorem 1' in https://arxiv.org/pdf/2206.09973
~~~~~

## Event 12

**File add · thin.md**

patch

~~~~~text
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
This is possible by the rank condition on $G_b$. The weight of $M$ is at most $(\eta+\tau)d^2$. It belongs to the sum for $(D_i,E_b^\perp)$, by taking a right inverse of $G_b^{\mathsf T}$ on row vectors to lift the displayed identity. Product expansion writes it as $M=L_{ib}+R$ with columns of $L_{ib}$ in $D_i$ and rows of $R$ in $E_b^\perp$, using at most $(\eta+\tau)d/\rho$ nonzero columns and rows. A good row of $R$ has weight at most $(\eta+(\eta+\tau)/\rho)d<\delta d$, so vanishes. Thus $L_{ib}$ agrees with all the good rows and still realizes $u_{ib}$. A nonzero column of $L_{ib}$ at $j$ is called a column fragment. It has at least $(\delta-\tau)d$ nonzero entries at good targets, all requiring $v_{aj}\ne0$ at those distinct $a$.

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

**Remaining issue.** Eliminating a single strip by [bounded expected-cost inverses](../xyz/strips.md) can leave a common syndrome on the intersection of the two strips. The lemma alone gives no lower bound there.
~~~~~

## Event 13

**File add · krylov.md**

patch

~~~~~text
# PC-90195 · Short controlled trajectories of a random binary incidence operator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

All entropy in this note is in bits. The proof uses the full local records to bound their number by entropy subadditivity, but only the much smaller alphabet of pairs of messages on one edge is used for a method-of-types sum.

## 1. Statement

Fix a field $\mathbb F_q$ of characteristic two, a degree $d$, and positive local dimensions

$$
0<r_R\le r_L<d/2.
$$

Each side of a bipartite graph has $n$ vertices with $d$ labeled sockets each. Match the $dn$ left sockets uniformly to the $dn$ right sockets. A vertex $v$ on side $s$ carries a matrix $F_v$ with $r_s$ rows and $d$ columns $f_{vj}$. Every such matrix is fixed before the matching and may vary with the vertex. On each side assume a fixed distribution of bases of socket columns, possibly depending on $F_v$, giving each socket inclusion probability $r_s/d$. For example, partition the sockets into $d/r_s$ disjoint bases and choose a uniform part. Assume also that every nonzero $z$ has $|F_v^{\mathsf T}z|\ge3$. The symmetric operator $A$ has, per matched pair $(v,j),(w,k)$, block $f_{vj} f_{wk}^{\mathsf T}$ from $w$ to $v$ and its transpose in reverse. Multiple edges contribute by addition.

Consider a trajectory

$$
y_0=x_0,\qquad y_{t+1}=A y_t+x_{t+1}\quad(0\le t<h),\qquad A y_h=0.
\tag{1}
$$

The $x_t$ are arbitrary controls, including controls chosen after seeing the graph. Fix any $\alpha>0$ and any $\beta<1/2$. Suppose $h\le\beta\log_q n$. At every time $t$ assume on each side the number of vertices with nonzero $x_t$ is at most $n p_t$, where $0\le p_t\le1/2$. Put

$$
\mathcal B=\sum_{t=0}^{h}
\big[H_2(p_t)+p_t r_L\log_2 q\big].
$$

**Lemma.** There are constants $\epsilon_0,c>0$ depending only on the fixed parameters such that with probability at least $1-2^{-cn}$ there is no trajectory (1) with $\mathcal B\le\epsilon_0$ and $y_h$ supported on at least $\alpha n$ vertices. The bound holds simultaneously over lengths and control profiles.

For example $p_t=n^{-\delta}$ at every step works for any fixed $\delta>0$. Exponentially decreasing bounds $p_t\le\epsilon b^{-t}$ with fixed $b>1$ also work for sufficiently small $\epsilon$, as do their reversals. Merely bounding total space-time weight by $\epsilon n$ allows a term of order $\epsilon\log h$ for the location in time. The lemma as stated does not charge that case a fixed budget.

## 2. Messages and counting

At socket $j$ of vertex $v$ write as outgoing message the length-$(h+1)$ word of scalars $f_{vj}^{\mathsf T} y_t(v)$. Its incoming message is the word at the other socket. In the local equations, $F_v$ times the vector of incoming symbols at time $t$ equals $y_{t+1}(v)+x_{t+1}(v)$ for $t<h$, and is zero for $t=h$. Thus all incoming words and the control record determine the states, by forward recursion including the specified initial state. Conversely, the states, controls and incoming words at nonbasis sockets determine the basis inputs at every time, **including the last**, by solving an invertible local system. The last zero equation is essential.

Classify any joint assignment by the empirical distribution $\pi$ of the ordered pair $(a,b)$ of left and right outgoing words on a matched edge. At a left socket the ordered pair is therefore (outgoing, incoming), while at a right socket the order is reversed. There are at most $(dn+1)^{q^{2(h+1)}}=2^{o(n)}$ types. For two fixed side records of this type, the probability that a uniform matching joins only equal ordered pairs is

$$
\frac{\prod_{a,b}(dn\,\pi(a,b))!}{(dn)!}
\le 2^{-dnH(a,b)+o(n)}
$$

uniformly, by the factorial estimate with error $O(q^{2(h+1)}\log n)$. Count each side's assignments separately subject to its own local requirements, its type and its per-time control counts. There are only $(n+1)^{2(h+1)}$ count profiles at a fixed length, so it suffices to use the actual counts and take their larger fraction on the two sides as $p_t$.

For one side take a uniform assignment among the admissible local records of that type and profile. Let $V$ be an independent uniformly chosen vertex, $J$ an independent uniformly chosen socket of that vertex, $Y$ its state record, $X$ its control record and $B_1,\ldots,B_d$ its incoming words on the left. Its outgoing words are $A_1,\ldots,A_d$. On the left $(A_J,B_J)$ has law $\pi$. Define

$$
H_L=H(Y,X,B_1,\dots,B_d\mid V).
$$

Subadditivity bounds the logarithm of the number of left assignments by $n H_L$. This step needs no enumeration of node types. Use $H_R$ for the corresponding entropy on the right. The control entropy $H(X\mid V)$ on either side is at most $\mathcal B$ by subadditivity in time and the zero versus nonzero split.

## 3. Nonpositive exponent

Write $I=I(a;b)$, $H_a=H(a)$ and $H_b=H(b)$. On the left draw a basis $S$ independently of the local record conditional on $V$. Since any basis of outgoing words determines $Y$,

$$
H(Y\mid V)\le
\frac{r_L}{d}\sum_j H(A_j\mid V)\le r_L H_a.
$$

The input words outside $S$ together with $Y,X$ determine the remaining inputs. With the same averaging,

$$
H(B_1,\dots,B_d\mid V,Y,X)
\le (1-r_L/d)\sum_j H(B_j\mid V,A_j)
\le(d-r_L)H(b\mid a).
$$

Accordingly define nonnegative slacks $D_L,D_R$ by

$$
\begin{aligned}
H_L&=H(X\mid V,Y)+r_L H_a+(d-r_L)H(b\mid a)-D_L,\\
H_R&=H(X_R\mid V_R,Y_R)+r_R H_b+(d-r_R)H(a\mid b)-D_R .
\end{aligned}
$$

Each slack is the sum of the two nonnegative gaps just described. In addition, forward recursion gives $H_L\le\mathcal B+dH_b$. Hence

$$
r_L(H_a-H_b)\le (d-r_L)I+D_L+\mathcal B.
$$

The exponent per vertex in the union bound is therefore at most

$$
\begin{aligned}
H_L+H_R-dH(a,b)
&\le 2\mathcal B +(r_L-r_R)(H_a-H_b)
 -(d-r_L-r_R)I-D_L-D_R\\
&\le 3\mathcal B
-\frac{r_R}{r_L}D_L-D_R-r_R(d/r_L-2)I .
\end{aligned}
\tag{2}
$$

All three negative coefficients are strictly negative even when the left and right dimensions differ.

## 4. A strict gap from the first positive-density time

We prove that along any sequence of feasible types and side assignments with $\mathcal B\to0$ and the asserted dense endpoint, $D_L+D_R+I$ is bounded away from zero. This implies uniform constants in the lemma by contradiction using (2).

Let $p(t)$ be the larger of the two nonzero fractions of outgoing socket symbols at time $t$. It is determined by the type. Initially $p(0)\le p_0$, and $p(t+1)\le d p(t)+p_{t+1}$ since any newly active vertex needs an incoming nonzero symbol or a control. At the endpoint $p(h)\ge 3\alpha/(2d)$. Choose $0<\eta<\min(3\alpha/(2d),1/(4d))$. At the first $t$ with $p(t)\ge\eta$, for sufficiently small control budget,

$$
\eta\le p(t)\le 1/3.
$$

Choose a side receiving this nonzero fraction, say the left after passing to a subsequence. The argument for the right is identical.

Suppose $D_L+D_R+I\to0$. The input part of the left slack contains $(d-r_L) I(B_J;V,J\mid A_J)$ by the final conditional entropy inequality. Together with $I=I(B_J;A_J)$ this implies $I(B_J;V,J,A_J)\to0$. For a sampled basis $S$, the difference

$$
\mathbb E_{V,S}
\left[
\sum_{j\notin S} H(B_j\mid V=v)
-H((B_j)_{j\notin S}\mid V=v,Y,X)
\right]
\tag{3}
$$

also tends to zero. Indeed the same difference with the first entropies conditioned additionally on $A_j$ is part of the slack, and their increase is at most $d I(B_J;A_J\mid V,J)=o(1)$. All expressions inside the average (3) are nonnegative.

Concretely, the vanishing of $I(B_J;V,J)$ says that the average divergence of the individual word marginals at fixed $v,j$ from the common marginal of $b$ tends to zero. The expression in (3) is the average divergence of the joint law of nonbasis inputs and $(Y,X)$ from the product of their individual input marginals and the law of $(Y,X)$. By Pinsker's inequality and marginalization, one may select $v,S$ with every individual input symbol at the chosen time tending in distribution to the same law $\mu$, and the nonbasis symbols asymptotically independent of one another and of $(Y,X)$. Here $d$ is fixed. Passing to subsequences on the finite field gives $\mu(0)\in[2/3,1-\eta]$. One can equivalently condition on the finitely many possible local matrices and bases when passing to the limit.

Choose a pivot $i\in S$. At time $t$, local inversion expresses its input symbol as a fixed linear combination of the nonbasis input symbols plus a function of $(Y,X)$, using zero for the terminal target if $t=h$. The row of $F_{v,S}^{-1} F_v$ for this pivot has a one at $i$, zeros at the other pivots, and total weight at least three. Thus there are at least two nonzero coefficients on the nonbasis inputs. Pass to a subsequence fixing the row coefficients and the law of the single-symbol offset in the limit. The pivot marginal $\mu$ is now the convolution of at least two independent, nontrivial, nonzero scalar multiples of $\mu$ and an independent offset.

Each scaled law has unique largest atom at zero with mass $\mu(0)>1/2$. Convolution of the first two has strictly smaller largest atom, since the second is supported at two or more points and the maximum of the first is unique. Further independent summands cannot increase the maximum. This contradicts the required pivot marginal. The strict entropy gap follows. Summing over the subexponential number of types, lengths and profiles proves the lemma.

## 5. Scope of the sampling assumption

Arbitrary nonzero column scalings fixed before the matching are allowed. The proof does not automatically cover weights chosen adversarially after the matching. The field size in the type count is that of a single transmitted symbol. Extra fixed block coordinates can instead be handled one scalar trajectory at a time when they decouple. A conclusion about spectrum avoidance or conditioning on rank properties requires an additional argument controlling that event's probability or reducing the trajectory to the unmodified scalar matrix.
~~~~~

## Event 14

**File update · krylov.md**

patch

~~~~~text
@@ -135,2 +135,56 @@
 
-Arbitrary nonzero column scalings fixed before the matching are allowed. The proof does not automatically cover weights chosen adversarially after the matching. The field size in the type count is that of a single transmitted symbol. Extra fixed block coordinates can instead be handled one scalar trajectory at a time when they decouple. A conclusion about spectrum avoidance or conditioning on rank properties requires an additional argument controlling that event's probability or reducing the trajectory to the unmodified scalar matrix.
+Arbitrary nonzero column scalings fixed before the matching are allowed. The proof does not automatically cover weights chosen adversarially after the matching. The field size in the type count is that of a single transmitted symbol. Extra fixed block coordinates can instead be handled one scalar trajectory at a time when they decouple. The following repair argument allows a constant field extension for spectral separation without changing the base in the trajectory length $h$.
+
+## 6. A quantitative gap independent of the scalar alphabet
+
+Here is an explicit version of Section 4. Use $\eta<\min(3\alpha/(2d),1/(4d))$ as there and require $\mathcal B$ small enough that $\max p_t<\min(\eta,1/12)$. On the receiving side call the slack $D$ and the local dimension $r$. Write
+
+$$
+\zeta=I+\frac{D}{d-r}.
+$$
+
+Then $I(B_J;V,J,A_J)\le\zeta$ and (3) is at most $D+d\zeta$. For given $v,S$ compare the joint law of $(Y,X)$ and the nonbasis inputs to the product of the law of $(Y,X)$ with independent copies of the **common** input law. The expected divergence is at most $D+2d\zeta$, by adding the divergences from the individual marginals to the common marginal. Passing to the selected symbol of a pivot, the expected total variation error of the corresponding independent-sum model is at most $\sqrt{D+2d\zeta}$ by Pinsker and Jensen. The actual pivot law differs from the common marginal in expected total variation by at most $\sqrt{d\zeta}$ even if the pivot index is selected from the sampled basis by an arbitrary fixed rule. These estimates use base-two divergence and the loose bound $\mathrm{TV}\le\sqrt{\mathrm{KL}}$.
+
+Let $p\in[\eta,1/3]$ be the common nonzero fraction at the selected time. The maximum atom of a sum of two independent nonzero scalings of this marginal is at most $(1-p)^2+p^2$. Indeed the probability is bounded by the product of the two $\ell_2$ norms, and the sum of squares of the nonzero masses is at most $p^2$. Additional independent summands only decrease this bound. Comparing the actual and predicted pivot masses at zero gives
+
+$$
+\eta/3\ \le\ p(1-2p)
+\ \le\ \sqrt{D+2d\zeta}+\sqrt{d\zeta}
+\ \le\ 2\sqrt{(1+2d)(D+I)} .
+$$
+
+Thus $D+I\ge\eta^2/[36(1+2d)]$. Up to the positive prefactors in (2) this is a strict gap depending only on $d,r_L,r_R,\alpha$. The field size enters the admissible control budget and the type count, not this gap. One may choose $\epsilon_0$ so that three times the budget is less than half the resulting exponent gap.
+
+## 7. Spectral repair at logarithmically many vertices
+
+Use the identical random matching, with the added assumptions $r_L>r_R$ and that the right local row codes contain no nonzero constant word. Suppose also that every nonzero vector killed by the map from right to left has support at least $\alpha n$ on the right, as guaranteed by the small-set lossless expansion in the application. Write $H$ for the rectangular matrix from left to right. Let $\Theta$ be any fixed finite Frobenius-stable set in the algebraic closure, containing zero. The following assertions hold with probability tending to one, intersected with the stated small-set expansion event.
+
+**Full row rank.** Count assignments of a single word $y_R$ with $H^{\mathsf T}y_R=0$ and send zero on the left. Use one scalar per socket. The same basis inversion bound on each side holds, with zero right-hand side in the local equations and no control budget. In the first line of (2) one has $H_a=0$, so the exponent is at most $-(r_L-r_R)H_b$. An active vertex on the right has at least three nonzero outgoing symbols, and no active vertex sends a constant tuple. Thus the maximum probability of any one symbol is at most $1-\alpha/d$. This lower bounds $H_b$ by $-\log_2(1-\alpha/d)>0$. There are only polynomially many types, proving the assertion.
+
+**Small Gram nullities.** For each $\theta\in\Theta$ work over the fixed finite field containing both the socket field and $\theta$. Count pairs
+
+$$
+z_L=H^{\mathsf T}y_R,\qquad H z_L=\theta y_R .
+$$
+
+The outgoing socket messages are the evaluations of $z_L$ on the left and $y_R$ on the right. As in Section 3, a local output and all input symbols off a basis determine the remaining inputs, even at $\theta=0$. The left state is determined by its incoming symbols. The right state need not be determined by its inputs, and (2) only uses forward determination on the left. Thus the exponent is nonpositive. The number of edge types and the factorial correction factors are polynomial in $n$ since the alphabet is fixed and only one symbol is transmitted in each direction. Hence the expected number of solution pairs is at most $n^{O(1)}$. Markov's inequality gives
+
+$$
+\dim\ker(HH^{\mathsf T}+\theta I)=O(\log n)
+$$
+
+with probability tending to one, simultaneously over the fixed set $\Theta$. Ranks are unchanged on passing to the algebraic closure.
+
+**Repair.** For a fixed such $H$, let $G_\theta=HH^{\mathsf T}+\theta I$ and $k_\theta=\dim\ker G_\theta$. As $H$ has full row rank, there are $k_\theta$ columns $h_j$ of $H$ whose scalar products with the kernel restrict to a basis of the dual of that kernel. Denote their indices by $T_\theta$ and take $T=\bigcup_\theta T_\theta$, of size $O(\log n)$. In variables $t_j$ for $j\in T$,
+
+$$
+D_\theta(t)=\det\left(G_\theta+\sum_{j\in T}t_j h_j h_j^{\mathsf T}\right)
+$$
+
+is nonzero and affine in each variable. For nonvanishing set the other variables to zero and change basis by congruence so that the first $k_\theta$ basis vectors span the kernel. The unperturbed form is zero there and nonsingular on the remaining block. The coefficient of $\prod_{j\in T_\theta}t_j$ is the determinant of that nonsingular block times the square of the determinant of the selected dual evaluations, up to a nonzero basis factor. Multiaffinity follows from the rank-one updates.
+
+Choose a fixed finite extension $E$ of the original finite field with $|E|-1>|\Theta|$. On each selected column allow a nonzero scaling $s_j\in E^\times$, so that $t_j=s_j^2+1$ ranges over $|E|-1$ distinct values. Interpolation on that grid gives choices making the product of the $D_\theta$ nonzero, since its individual degrees are at most $|\Theta|$. The interpolation is valid over the algebraic closure even if $\theta\notin E$. The repaired matrix $\widetilde H$ has nonsingular Gram matrix avoiding $\Theta$. The adjacency has semisimple zero and no nonzero eigenvalue $\lambda$ with $\lambda^2\in\Theta$. Scaling the left coordinates is a local change of row basis of the port matrices, so it preserves the port row codes over $E$.
+
+**Transfer of the trajectory bound.** Relative to any fixed basis of $E$ over the original field, the unmodified adjacency acts independently on each scalar component. The difference between repaired and original adjacencies has output supported on at most $(d+1)|T|$ vertices, irrespective of the input. A trajectory for the repaired operator gives component trajectories for the original operator with additional controls on these vertices, also in the terminal equation. To use (1) literally, append one step with a control supported there to obtain terminal state zero. The strict-gap argument uses a positive-density time anywhere in the trajectory, so it applies with the preceding dense state in place of the last one. At least one scalar component of a dense state has at least the original support divided by $[E:\mathbb F_q]$. The extra budget is $O(h\log^2 n/n)=o(1)$, and a fixed number of added steps can be absorbed by taking the length coefficient slightly smaller than $1/2$. The trajectory event on the original matching was uniform over all small controls, so dependence of the repair on the matching is harmless.
+
+For a binary base one may take $E$ in a tower of quadratic extensions and represent its elements by symmetric binary matrices respecting multiplication and transpose. At one step over a field $K$ choose $b$ for which $x^2+x+b$ is irreducible, choose $c^2=b$, and represent the generating root by $\left(\begin{smallmatrix}0&c\\c&1\end{smallmatrix}\right)$. Such $b$ exists because the map $x\mapsto x^2+x$ on $K$ has a two-element kernel. Iterating the representation works since all represented field elements commute. In this representation the binary operator is the underlying linear operator over $E$ restricted to binary scalars. Its spectrum over the algebraic closure is the union of the spectra of the conjugate field matrices (the finite extension is separable). A Frobenius-stable forbidden set stays excluded. In particular the construction can take $\Theta=\{0\}\cup\{\lambda^2:\lambda\in\Sigma_C\}$ for any fixed Frobenius-stable set $\Sigma_C$ of nonzero eigenvalues of the third axis.
~~~~~

## Event 15

**File add · assembly.md**

patch

~~~~~text
# PC-90195 · Balanced XYZ products within an arbitrary power of the membrane bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** For every fixed $0<\varepsilon<1$ there is a family of binary XYZ products with bounded input row and column weights, all six input dimensions of order $n$, $N=\Theta(n^3)$, $K=\Theta(n^3)$ and

$$
D=\Omega_\varepsilon(n^{2-\varepsilon}).
$$

Equivalently, for every fixed $\zeta>0$ the distance can reach $\Omega_\zeta(N^{2/3-\zeta})$. All constants, including the degree bound, are fixed before taking the family limit. The endpoint $\Omega(N^{2/3})$ is not established by this argument.

This proof uses the [thin-strip lemma](../crossing/thin.md), the [bounded-cost inverses](strips.md), the [trajectory and repair lemmas](krylov.md), and the quotient detection and third-axis constructions from [#13057](https://github.com/OpenRSI-Foundation/physics-commons/issues/13057). The polynomial quotient method originates in [Zhang and Cui, #2423](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423).

## 1. The three axes

Use bit/check adjacencies $A,B,C$ over $\mathbb F_2$, acting in separate tensor factors. Write $P=A+C$, $Q=B+C$. The even-site components $(u,v)$ of a commuting error satisfy $Pu=Qv$, and stabilizers add $(Qw,Pw)$ for odd-site $w$. The Pauli weight is the union of the supports. We use the two tests detecting $u$ modulo $\operatorname{im}Q$ and $v$ modulo $\operatorname{im}P$.

### Third axis

Take the lifted graph $C=G_{d_c}(j)$ from Sections 1–2 of the [second construction of #13057](../../round7/xyz/lifts.md) with no multiplier. Its check count is $n=d_c^2 2^j$ and bit count $2n$. We use four properties proved there.

1. Its check matrix has nonsingular check Gram matrix, so zero is semisimple for the adjacency and its kernel is supported on bits.
2. Its degree is at most $\Delta=2d_c$. Its nonzero binary spectrum $\Sigma$ is fixed throughout the tower.
3. There is a constant $\kappa_c>0$ such that for every $T$ of at most $\kappa_c n$ scalar coordinates, the inclusion $\iota_T$ admits a polynomial recovery map

$$
L_T(t)(C+tI)\iota_T=I_T,\qquad \deg L_T<h,
\qquad h\le 2\log_{\beta_c} n+O_{d_c}(1),
\quad \beta_c=\frac{\sqrt{d_c}}{60\cdot32^2}.
$$

4. One may take $d_c$ to be any sufficiently large fixed power of two.

Choose $d_c$ first so that $2/\log_2\beta_c<1/4$. Thus for all sufficiently large $n$ the height $h$ is less than $(1/3)\log_2 n$. This choice is independent of the degrees of the first two axes.

### First and second axes

Take each graph on $n$ left and $n$ right vertices with $d$ sockets per vertex, using the random matching model of [the trajectory lemma](krylov.md). The left vertices carry bits and the right vertices checks, in blocks of dimensions

$$
r_L=d/g,\qquad r_R=d/(2g),
$$

where $g>16(5+\Delta)$ is a fixed integer. Choose $d$ a sufficiently large fixed multiple of $2g$. The same binary port matrix may be used at all vertices of a given side and axis, giving four matrices in total. A port matrix of $r$ rows defines a binary row code of length $d$. We simultaneously impose the following conditions.

* Its row code has distance at least $d/4$ and excludes the all-ones vector. Its dual has distance at least $\delta d$ for some fixed $\delta>0$, which we also take at most $1/4$.
* The ports split into disjoint bases of $r$ columns.
* For any choice of one side on each of the two axes, the resulting row codes $D,E$ have uniform product-expansion constant $\rho>0$ for each of $(D,E),(D^\perp,E),(D,E^\perp)$, in the convention of the thin-strip lemma.

For existence, sample the four generator matrices with independent fair binary entries. The distance bounds and exclusion of the all-ones word hold with probability tending to one by a union bound, since $H_2(1/4)<1-1/g$ and one can choose $H_2(\delta)<1/(2g)$. Conditional on full row rank, independent row spaces are uniform, as are their duals at the complementary dimensions. [Kalachev and Panteleev, Theorem 1](https://arxiv.org/pdf/2206.09973#page=7) gives the stated product expansion for each pair with probability tending to one. A fixed partition into disjoint bases has probability bounded below by a positive constant as $d$ grows, by the product formula $\prod_{i=1}^r(1-2^{-i})$ for invertibility of each independent square block. The number of such blocks is fixed. Thus all conditions hold together for sufficiently large $d$, with fixed $\rho,\delta$. The degree $d$ can now be increased to meet every numerical lower bound below before fixing the port matrices and sampling the large graphs.

We use simple graphs satisfying

$$
d|X|-|N(X)|\le2|X| \qquad (|X|\le\xi n)
\tag{1}
$$

for a fixed $\xi>0$. In the matching model, exposing $d x$ sockets on one side gives conditional repeated-hit probability at most $2dx/n$ for $x\le n/2$. A union bound for at least $2x$ repeated hits in any set of size $x$ is at most $\binom n x\binom{dx}{2x}(2dx/n)^{2x}\le(C_d x/n)^x$. Sum to sufficiently small $\xi n$ on both sides. The two sides have disjoint opposite vertex sets. Simplicity has limiting probability $\exp(-(d-1)^2/2)>0$ at fixed $d$. To see this, count double-edge witnesses by choosing two sockets at a vertex on each side and one of their two bijections. The expected count is $n^2\binom d2^2 2/[(dn)(dn-1)]$. For each fixed factorial moment the disjoint-vertex choices give the corresponding power of its limit. All other compatible distinct witnesses contribute $O_d(1/n)$ for that fixed moment, since in every connected overlap component with more than one witness the number of prescribed socket pairs exceeds the number of vertices. This gives the Poisson limit by factorial moments. Hence the events below of probability tending to one can be intersected with simplicity.

For a vector supported on $s\le\xi n$ vertices the outgoing ports carry at least $ds/4$ nonzero symbols. By (1), at most $4s$ ports go to nonsingleton receivers. Every surviving singleton contributes a nonzero block. This gives small-support expansion, in particular the minimum-support hypothesis of the full-row-rank argument in Section 7 of [the trajectory proof](krylov.md).

Apply that proof with $\Theta=\{0\}\cup\{\lambda^2:\lambda\in\Sigma\}$ independently for $A$ and $B$. Use a fixed field $E$ of degree $e$ over $\mathbb F_2$ in its symmetric binary representation, chosen so $|E|-1>|\Theta|$. After the coordinate scalings in that proof, both check matrices have full row rank and invertible Gram matrices and both nonzero spectra avoid $\Sigma$. The row count and column count on each fast axis are now $e r_R n$ and $e r_L n$. Only $O(\log n)$ vertices on each axis have their local matrix changed. At every other vertex the edge factors are binary port columns with an independent identity on that axis's $e$ scalar components.

We require the trajectory exclusion with time bound $(2/5)\log_2 n$ on the unrepaired binary graphs and with density threshold, for example, $\xi/(2e)$. All these are fixed parameters. On a repaired graph every nonzero kernel vector has at least $\xi n$ occupied vertices, by the same singleton count since the port codes retain their minimum distance over $E$. The binary component projection of any such vector is dense on at least one of the $e$ components. Changes to the operator insert extra controls only at the repaired vertices and their immediate neighbors. Thus no such vector is reachable from zero by $h+O(1)$ steps with all controls supported on $O(n^{1-\varepsilon}+\log n)$ vertices per step. Indeed the control entropy budget of Section 1 of [the trajectory proof](krylov.md) is $O(n^{-\varepsilon}\log^2 n+\log^3 n/n)=o(1)$, and one last controlled step can make the unrepaired terminal equation zero. This excludes all choices of the controls, even when made after the matching and the repair.

All three input aspect ratios are $1/2$. In particular $N=\Theta(n^3)$ and $K=N/14$. For the equality, the only kernel of the generator map before imposing parity is the tensor product of the three bit kernels, since $C$ has semisimple zero and its nonzero spectrum is disjoint from that of $A$. This kernel has even parity and yields no generator relations on odd sites. This is the calculation following Lemma 1 in [the first construction of #13057](../../round7/xyz/proof.md).

## 2. Binary tensor factors and the two strips

Assume for contradiction that there is a nontrivial commuting error of weight at most $n^{2-\varepsilon}$. We use the [thin-strip lemma](../crossing/thin.md) with the following conventions to ensure it applies unchanged to the independently binary-expanded factors.

* Preselect the $O(\log n)$ repaired vertices on each fast axis as permanent seeds of its exceptional set. Include them in the seed bound additively at all times. The closure estimate, the retained-weight contraction and the bound on total touched sites use no other property of those seeds.
* On the retained rectangle all source and target vertices used by the local proof are unmodified. Fix the binary component of the first extension and the binary component of the second extension separately. The two edge maps then act by the original binary port matrices, and $C$ is binary. Apply the proof at each pair of components, using common exceptional sets grown from the union of touched sites. Equivalently, the pair of component labels is an extra part of the third scalar coordinate, with $C$ acting separately on each copy. Edges leaving the retained rectangle can mix these labels at a repaired destination. This affects only the bound on newly touched sites, by a fixed factor at most $e^2$. In particular the two extension factors are never identified over a common field.
* One may use the smaller line cutoff $\xi_0 n$ with $\xi_0=\delta\xi/4$ for seeding. Then the preliminary degree count bounds the number of heavy centers on a thin line by $2\xi_0 n/\delta\le\xi n$ before using (1). Take $d$ large enough for every contraction inequality in that lemma.

This gives a commuting representative of weight $O(n^{2-\varepsilon})$ on the union of an $A$ strip $I$ and a $B$ strip $J$, each of size $O(n^{1-\varepsilon}+\log n)$. All weights used here differ from counting individual binary components by fixed factors only.

We may arrange that $u$ lies entirely on the $B$ strip $J^+$ and $v$ entirely on the $A$ strip $I^+$, where a superscript $+$ adds the immediate neighbors. Indeed any nonempty subset of a strip has a vertex missing at most five private outside neighbors, by (1) and the bound of four nonsingleton incidences per vertex on average. Section 4 of [the inverse argument](strips.md) applies since

$$
\frac{d/4-5}{r_L}-5-\Delta>0
$$

for our choices. For inversion on one axis treat the other axis's binary coordinates as auxiliary labels. Only the chosen axis uses arithmetic over $E$. Each inverse is a binary linear map commuting with the other axis and with $C$. Section 3 of the same argument then gives the stated representative with weight still $O(n^{2-\varepsilon})$. Rename the resulting strips $I,J$.

## 3. Contract one axis and localize the third

By Lemma 1 of [#13057](../../round7/xyz/proof.md), either $u$ is nonzero modulo $\operatorname{im}Q$ or $v$ is nonzero modulo $\operatorname{im}P$. Suppose the first, swapping $A,B$ if needed. Since $B,C$ have disjoint nonzero spectra and semisimple zero,

$$
\ker(B+C)=\ker B\otimes\ker C
$$

on those two axes. Symmetry gives a binary vector $\ell\in\ker B$ whose contraction $U=\langle\ell,u\rangle$ has nonzero projection $Y$ to $V_A\otimes(V_C/\operatorname{im}C)$. Contract $v$ likewise to $V$. We obtain

$$
(A+C)U=CV,\qquad
\operatorname{supp}_A V\subseteq I,\qquad
|U|=O(n^{2-\varepsilon}),\qquad A Y=0 .
\tag{2}
$$

Here $A$ still acts on its own binary expansion. No projection or contraction increases the initial bound on the number of occupied blocks in $U$.

Enlarge $I$ to a set $S$ by adjoining any vertex with more than $d/16$ neighbors in the current closed neighborhood of the set. As in the thin-strip closure estimate, $(d-2)|S|\le (d+1)|S|-(d/16)(|S|-|I|)$ throughout the growth while $|S|\le\xi n$. Hence $|S|\le 2|I|$ for sufficiently large $d$ and the size cutoff cannot be reached. Every vertex outside $S$ has at most $d/16$ neighbors in $S^+$.

For each scalar third coordinate $c$ let $t_c$ count nonzero vertex blocks of $U(:,c)$ outside $S$. If $t_c\le\xi n$, singleton counting on these vertices shows that at least

$$
D_* t_c,\qquad D_*=d/4-d/16-4,
$$

nonzero blocks of $AU(:,c)$ lie outside $S^+$. Contributions from $S$ cannot reach them. At these outputs $V$ vanishes, so by (2)

$$
D_* t_c\le\sum_{c'\sim c} t_{c'} .
\tag{3}
$$

Let $H=\{c:t_c>\xi n\}$. Then $|H|=O(n^{1-\varepsilon})$. Choose the fixed $d$ so large that $D_*>\Delta$ and

$$
\frac{\log(1+\Delta)}{\log(D_*/\Delta)}<\varepsilon/2.
$$

If a positive $t_c$ occurs outside $H$, one neighbor has $t_{c'}\ge(D_*/\Delta)t_c$. Since $t_c\le 2n$, iterating this choice reaches $H$ in at most $1+\lceil\log_{D_*/\Delta}(2n)\rceil$ steps. Thus all nonzero columns outside $S$ lie in a set $T$ of third coordinates of size $O(n^{1-\varepsilon/2})$, by a ball count in the **third** graph. In particular $|T|\le\kappa_c n$ for all sufficiently large $n$.

## 4. Extract a short trajectory

Use the third-axis polynomial recovery operator of Section 1 and put

$$
F(t)=I+(C+tI)\iota_T L_T(t),\qquad X(t)=F(t)U .
$$

If $T$ is empty use $F(t)=I$. Its degree is at most $h$, and $F(t)(C+tI)\iota_T=0$. By (2),

$$
(A+tI) X(t)=F(t)CV+F(t)(C+tI)U .
$$

Every coefficient on the right has $A$ support inside $S$: the first term by the support of $V$, the second because each row of $U$ outside $S$ is supported on $T$. Moreover the image of $X(0)$ modulo $\operatorname{im}C$ is $Y\ne0$. Choose a binary functional on that quotient detecting $Y$, and apply its pullback to all coefficients of $X(t)$. The result is a polynomial $z(t)=\sum_{i=0}^{h}z_i t^i$ on the first axis with

$$
z_0\ne0,\qquad A z_0=0,\qquad
\operatorname{supp} z_h\subseteq S,\qquad
\operatorname{supp}(A z_i+z_{i-1})\subseteq S\quad(1\le i\le h).
$$

Thus $z_h,z_{h-1},\ldots,z_0$ form precisely a trajectory (1) of [the entropy lemma](krylov.md), with terminal state a nonzero kernel vector. The exclusion in Section 1 gives the contradiction. This proves the theorem.

## 5. Order of the choices

Fix $\varepsilon$, then $d_c$ and the resulting $\Delta,\Sigma,\kappa_c,E,e$. Choose $g$, then fixed product-expansion and distance constants valid for the four local rates. Choose a sufficiently large $d$ meeting the thin-strip contraction, inverse cost and third-axis ball inequalities. Choose the four port matrices. Take $\xi$ sufficiently small for (1) at this fixed degree and use the trajectory theorem with density $\xi/(2e)$. Finally let the third-axis tower grow, choosing the two fast graphs and repairing them for each $n$. The only dependence of the third-axis ball inequality on $\varepsilon$ is a requirement on the fixed degree $d$. The proof does not give one common degree bound for a limit $\varepsilon\downarrow0$.
~~~~~

## Event 16

**Research assistant message**

message

~~~~~text
我已把两条带的规约、谱修复和二元化接成一份下界证明初稿。接下来会逐条检查，也会检验能否把任意小的指数损失完全去掉。
~~~~~

## Event 17

**Coordinating assistant message**

message

~~~~~text
现在有一份可逐步核查的 PC‑90195 候选证明。它把平衡三轴的距离下界从上一轮的 \(N^{1/2-\varepsilon}\) 提到任意固定 \(\varepsilon>0\) 下的 \(N^{2/3-\varepsilon}\)，码率为 \(1/14\)。度数上限依赖 \(\varepsilon\)，所以原题要求的精确 \(2/3\) 指数仍有差距。我会先独立复核这份证明，再继续攻端点。
~~~~~

## Event 18

**File add · circuit.md**

patch

~~~~~text
# A third axis from a layered encoder

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This construction is used for [PC-90195](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001). It is motivated by the recursive linear-size encoders of [Spielman](https://www.cs.yale.edu/homes/spielman/PAPERS/linearTimeIT.pdf). We give the construction and probability estimates in full. Both directions of propagation in the circuit matter for its use as an XYZ axis.

## 1. Required properties

There are fixed positive constants $\Delta,\kappa,c_1$, an unbounded sequence $n$ and binary matrices $H_C$ of size $4s$ by $2(n+2s)$ with $s=\Theta(n)$ such that, for
$$
 C=\begin{pmatrix}0&H_C^{\mathsf T}\\H_C&0\end{pmatrix},
 \qquad r_h(t)=1+t^h,
$$
the following hold.

* The maximum row weight of $C$ is at most $\Delta$. The check Gram matrix $H_C H_C^{\mathsf T}$ is nonsingular. Every nonzero vector of $\ker C$ has weight greater than $\kappa n$.
* There is a power of two $H<\tfrac14\log_2 n$ such that $C r_H(C)=0$. In particular zero is semisimple, the only other possible eigenvalue is one, and $r_H(C)$ projects onto $\ker C$ along $\operatorname{im} C$.
* For each $0\le m\le\kappa n$ there is a power of two $h=h(m)\le c_1\log_2(2+m)$ with the following property, uniform over coordinate sets $T$ of size at most $m$:
$$
 \operatorname{supp}(C^j y)\subseteq T\quad(0\le j\le h+1)
 \quad\Longrightarrow\quad r_h(C)y=0.                         \tag{1}
$$
Equivalently, writing $\pi$ for restriction to $T^c$, there exist linear maps $M_j$ such that
$$
                 r_h(C)=\sum_{j=0}^{h+1} M_j\pi C^j .          \tag{2}
$$
Indeed the kernel of the stacked observations lies in that of $r_h(C)$, so define the induced map on their image and extend it linearly. No sparsity is required of these $M_j$.

Binary weights below count individual bits. Circuit sizes and the intermediate expansion statements in Sections 2–4 count symbols over $\mathbb F_4$.

## 2. Two families of layer maps

Fix $b=2^{128}$, an integer $K=128$, and $n=n_* b^l$ with $n_*$ a sufficiently large fixed integer. Put $m_i=n/b^i$ for $0\le i\le l$. These constants prioritize simple inequalities. No practical size is claimed.

We use the following elementary fact about rectangular matrices between layers of fixed size ratio. For any sufficiently large integer $a$ and fixed positive integer $b'$ match the sockets of $M$ vertices of degree $a$ uniformly to the sockets of $M/b'$ vertices of degree $a b'$. With probability tending to one as $M$ grows, on either side of the matching any set $X$ of at most $\lambda M$ vertices has at most $2|X|$ repeated hits, for some $\lambda>0$ depending only on $a,b'$. For a set of size $x$ expose all its sockets in order. At each step the conditional probability of hitting a previously reached vertex is at most $C x/M$ for a constant $C$ provided $x\le M/(2b')$, since at least half the sockets are unexposed. The union bound for $2x$ repeated hits at some set of this size is at most
$$
 \binom Mx\binom{a b' x}{2x}(C x/M)^{2x}
 \le (C' x/M)^x .
$$
Sum on both sides up to $\lambda M$ with $C'\lambda<1/2$, using domination by $2^{-x}$ and convergence to zero at each fixed $x$. Give the matched edges arbitrary nonzero field weights, adding parallel contributions. At most $4|X|$ incidences reach nonsingleton targets, so the resulting linear map and its transpose increase every nonzero weight at most $\lambda M$ by a factor of at least $a-4$. This estimate only uses singleton hits.

Take $a=12$ and $b'=b$ to choose sparse downward matrices
$$
 D_i:\mathbb F_4^{m_i}\longrightarrow \mathbb F_4^{m_{i+1}}
$$
with the preceding expansion. Fix a constant $0<\eta<1/8$ at most the resulting $\lambda$. In particular a nonzero $y$ of weight less than $\eta m_i$ has $D_i y\ne0$.

We also choose sparse upward matrices $R_i$ of size $K m_i$ by $K m_{i+1}$ and injection matrices $P_i$ of size $K m_i$ by $m_i$. Define the recursion
$$
     y_0=x,\qquad y_{i+1}=D_i y_i,\qquad
     z_l=P_l y_l,\qquad z_i=P_i y_i+R_i z_{i+1}\quad(i<l).
                                                               \tag{3}
$$
It will have the following two properties.

1. For every $i$, every nonzero input $y_i$ gives $|z_i|\ge K m_i/8$ after running the recursion from that layer.
2. Each $R_i$ and its transpose increase every nonzero weight up to $\eta' K m_i$ by a factor at least two for some fixed $\eta'>0$.

Choose $P_l$ using independent uniform entries. Each fixed nonzero input has independent uniform output symbols, so the probability of weight below $K m_l/8$ is at most $\exp(-K m_l/8)$ by the multiplicative Chernoff bound. This suffices after a union bound over $4^{m_l}$ inputs. Its dimensions are constant since $m_l=n_*$.

Now proceed from bottom to top, with the maps below level $i$ fixed. Take $M=K m_i$. Each of $R_i,P_i$ is sampled from the socket construction with $M$ output vertices of degree $a'$ and input vertices of respective degrees $ba',Ka'$. Use independent uniform nonzero edge weights in $\mathbb F_4$ and choose the fixed $a'$ large enough that $a'\eta\ge 4$ and $a'\ge 12$. For any fixed nonzero $y_i$, either $y_i$ has relative weight at least $\eta$ or $D_i y_i\ne0$ and $z_{i+1}$ has relative weight at least $1/8$. Thus in at least one matching the active inputs use at least $\eta a'M$ sockets. The probability of their missing a specified half of the output vertices is at most $2^{-\eta a'M}$ by sampling without replacement. Therefore except with probability at most $2^{M-\eta a'M}$ at least $M/2$ output vertices have an active incidence. Conditional on the matchings, those positions are independently nonzero with probability at least $2/3$, since revealing all but one active weight in a row leaves at most one of its three values causing cancellation. The probability of fewer than $M/8$ nonzero outputs is at most $\exp(-M/16)$ by Chernoff, since the mean is at least $M/3$. The union bound over the at most $4^{m_i}$ possible inputs tends to zero, using $K=128$. By the socket estimate the required two-sided expansion of $R_i$ also holds with probability tending to one. Choose $n_*$ large enough for the existence of good choices at every possible layer size. This argument chooses one layer at a time and does not require independence of the final choices.

## 3. Circuit equations and the symmetric adjacency

Let $w$ be the $s$ circuit symbols consisting of $y_1,\ldots,y_l$ followed by $z_l,\ldots,z_0$ in that order. The total
$$
               s=\sum_{i=1}^l m_i+K\sum_{i=0}^l m_i
$$
is $\Theta(n)$. Write (3) as $w=L w+P x$, where $L$ is strictly block lower triangular, and put $M=I+L$. The only connections from the first chain into the second are the $P_i$ shortcuts. There are no connections back. All matrices have bounded row and column weight, uniformly in $l$. Each directed path uses at most $2l+1$ circuit layers. In particular $L^{2l+1}=0$ for $l\ge1$.

Use $s$ extra symbols $v$ and take
$$
 H_0=\begin{pmatrix}P&M&0\\0&0&I_s\end{pmatrix},
 \qquad U=\begin{pmatrix}I&0\\I&I\end{pmatrix},
 \qquad \widehat H=U H_0\,\operatorname{diag}(I_n,U).
$$
Both changes of basis are local and involutory. The kernel of $\widehat H$ consists of $(x,w,w)$ with $M w=P x$. Its distance is at least $K n/8$ by the final $z_0$ layer in (3).

Set $B_0=P P^{\mathsf T}+M M^{\mathsf T}$. Since
$$
 U U^{\mathsf T}=\begin{pmatrix}I&I\\I&0\end{pmatrix},\qquad
 U^{\mathsf T}U=\begin{pmatrix}0&I\\I&I\end{pmatrix},
$$
the Gram matrix $\widehat H\widehat H^{\mathsf T}$ is similar, by conjugation with $U^{\mathsf T}$, to
$$
 U^{\mathsf T}U\begin{pmatrix}B_0&M\\ M^{\mathsf T}&0\end{pmatrix}
 =\begin{pmatrix}M^{\mathsf T}&0\\ B_0+M^{\mathsf T}&M\end{pmatrix}.
                                                               \tag{4}
$$
It is nonsingular and its difference from the identity is nilpotent, of index at most $2(2l+1)$ by the triangular form.

Replace $\mathbb F_4$ entries by binary multiplication matrices, using $1\mapsto I_2$ and a root of $t^2+t+1$ mapped to $\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$. These matrices are symmetric and respect addition and multiplication. The replacement commutes with transpose, and one symbol is nonzero exactly when at least one of its two binary components is nonzero. This gives the asserted matrix $H_C$, the weight bound, and the distance statement for any fixed $0<\kappa<K/8$ since full row rank makes the check part of $\ker C$ zero.

Let $J=I+H_C H_C^{\mathsf T}$. For $k\ge0$ and any bit and check parts $(v_b,v_c)$,
$$
 C(I+C^2)^k(v_b,v_c)
    =(H_C^{\mathsf T}J^k v_c,\ J^k H_C v_b).                   \tag{5}
$$
Choose the least power of two $H\ge4(2l+1)$. Equation (4) implies $J^{H/2}=0$. Since $(1+t^2)^{H/2}=1+t^H$ in characteristic two, (5) proves $C r_H(C)=0$. Also $H<8(2l+1)<\tfrac14\log_2 n$ for all sufficiently large $l$. On the kernel $r_H(C)$ is the identity and on the image it vanishes, proving the projection assertion.

## 4. The local height estimate

First consider just one of the two directed chains of $L$, or the reverse chain with its maps transposed. Denote its shift operator by $D$. There is a function $a(m)=O(\log_2(2+m))$, uniform in $n$, such that
$$
 |D^j v|\le m\quad(0\le j\le a(m))\quad\Longrightarrow\quad D^{a(m)}v=0.
                                                               \tag{6}
$$
Indeed the layers have distinct geometrically spaced widths within a chain. Start with any one component surviving through all the steps. Its successive images have weight between $1$ and $m$, since distinct starting layers move to distinct layers for as long as they survive. For every transition whose larger layer width exceeds $m/\min(\eta,\eta')$ the weight at least doubles by Section 2. There are only $O(\log_2(2+m))$ other transitions and they form a single consecutive interval, at an end of the path, since the widths vary monotonically. Each consecutive run of doubling transitions has length at most $\log_2 m$. This bounds the length of any surviving path and proves (6) on increasing the constant. For $m=0$ take $a(0)=1$.

The same conclusion for $L$ and $L^{\mathsf T}$ follows with height $2a(m)$. Kill the first diagonal chain before applying (6) to the other one. Once the first chain is zero it stays zero and the off-diagonal connections make no further contribution. The order reverses for the transpose. Applying this argument again to the two blocks in (4) gives the following implication: if $J^j v$ has binary weight at most $m$ for $0\le j\le4a(2m)$, then $J^{4a(2m)}v=0$. The factor two allows for the local conjugation $U^{\mathsf T}$ and each binary support bounds its number of nonzero field symbols.

Choose $h$ the least power of two at least $8a(2m)$. Under the hypothesis of (1), for $0\le j\le h/2$ both $J^j v_c$ and $J^j H_C v_b$ have binary weight at most $m$. These vectors are check parts of $(I+C^2)^j y$ and $(I+C^2)^j C y$, hence supported on the same prescribed $T$. The preceding implication and (5) now give $C r_h(C)y=0$. But $r_h(C)y$ is itself supported on $T$ and the kernel distance exceeds $m$. It must vanish. This proves (1) and completes the construction.
~~~~~

## Event 19

**Research assistant message**

message

~~~~~text
第三轴的新构造给出了对数长度的多项式关系。现在可以按每条带的实际重量分层，把多次控制所需的信息量一起估计。我会把这一步和前面的规约写成完整证明，再检查各层的常数是否能同时满足。
~~~~~

## Event 20

**File add · endpoint.md**

patch

~~~~~text
# PC-90195 · Balanced XYZ products with quadratic distance in the axis length

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** There are binary XYZ products with uniformly bounded input row and column weights, all six input dimensions of order $n$, and

$$
N=\Theta(n^3),\qquad K=\Theta(n^3),\qquad D=\Theta(n^2).
$$

Here $n$ runs along an infinite sequence. In particular $K/N$ is bounded below by a positive constant and the distance is $\Omega(N^{2/3})$.

We use the [thin-strip reduction](../crossing/thin.md), [bounded-cost inverses](strips.md), [trajectory counting and spectral repair](krylov.md) and [circuit construction](../crossing/circuit.md). The argument uses the XYZ-product conventions of [Leverrier, Apers and Vuillot](https://arxiv.org/abs/2011.09746) and builds on the quotient and polynomial methods of [Zhang and Cui, #2423](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423) and the two-test argument of [#13057](https://github.com/OpenRSI-Foundation/physics-commons/issues/13057).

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

Use the [circuit axis](../crossing/circuit.md) with $n$ input symbols over $\mathbb F_4$ and $s_c=\Theta(n)$ gates. It has $2(n+2s_c)$ binary bits, $4s_c$ checks and invertible check Gram matrix. We use the following consequences of its construction. Its binary maximum degree $\Delta$ is fixed. Its kernel is supported on bits and has minimum weight at least $\delta_C n$ for some $\delta_C>0$. There is an even power of two $H<\tfrac14\log_2 n$ such that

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

Importantly, if $\Pi u=\Pi v=0$, then (1) is a stabilizer, by taking $w=P^{-1}v$ on the image summand. Indeed $P,Q$ commute and $P$ reverses parity. This detection criterion needs no separation between $A$ and $B$.

## 2. A representative supported on crossing strips

Suppose for contradiction that a sequence of nontrivial commuting errors has weight $o(n^2)$. We count occupied vertex blocks on each of the first two axes, and scalar coordinates on the third. This changes weights by fixed factors only.

Apply the [thin-strip lemma](../crossing/thin.md) with the repaired vertices as additional permanent seeds. Their number $O(\log n)$ on either axis adds to the seed bound and leaves the retained-weight contraction unchanged. On the retained rectangle the source and target port matrices are unmodified. Treat the two extension components as separate binary labels on the third coordinate, with $C$ acting independently on each copy. The local proof then uses only binary port matrices, one pair of labels at a time, with common exceptional sets. An edge leaving the retained rectangle may mix labels at a repaired endpoint, increasing the bound on newly touched sites by a factor at most $e^2$. Thus the two extension factors are never identified. One can use the line cutoff $\delta\xi n/4$ for seeding, which also ensures the heavy-center estimates are inside the range of (3).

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

To prove this, let $H_X=\{c:t_c>\xi n\}$. If empty we are done by (6). Otherwise $|H_X|\le M/\xi$. Put $\lambda=\Delta/D_*<1$ and let $T$ be the radius-$r$ neighborhood of $H_X$ in the third graph, where $r=\lceil 3\log_{1/\lambda} M\rceil$. Summing (6) over sites of distance greater than $j$ gives

$$
\sum_{\operatorname{dist}(c,H_X)>j} t_c
\le\lambda\sum_{\operatorname{dist}(c,H_X)>j-1}t_c\qquad(j\ge1).
$$

Therefore $|T|\le (M/\xi)(1+\Delta)^r=M^{O(1)}=o(n)$ and $\sum_{c\notin T}t_c\le n/M^2$. This accounts only for the support outside the fixed closure. To keep the controls small even if $R_A$ is much larger than $I'$, we next repeat the argument with the **current** closure $R'$ generated from $I'$ by the same rule as in Section 2. This gives $|R'|\le 2n/m$. In (6) we may use $R'$ in place of $R_A$, since the right-hand side of (5) is supported on $I'$. Use the resulting $T$ and exterior counts in what follows, with $T=\varnothing$ if there are no heavy sites. We have shown that the union of $A$ supports of all $X_c$ for $c\notin T$ is contained in a set $D$ of size at most $2n/m+n/M^2$, containing $I'$.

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

At each fixed $c$ these are a controlled trajectory from zero back to zero, in decreasing order of $k$, with controls supported on $D$. Its length is $O(\log M)=O_b(\log m)$, and its entropy budget by the elementary control bound is $O_b(\log^2 m/m)=o(1)$. It lies within the time bound because $m$ is at most polylogarithmic. Choose a fixed small $\alpha>0$ as the density excluded by the trajectory lemma. Every column of every $E_k$ has weight less than $\alpha n$.

We spell out the resulting bound on the $Y_k$, since small controls alone need not keep those states sparse. Put $D_0=d/4-4$ and take $0<\lambda_0<\xi$ so small that $\Delta\lambda_0<\xi/2$. Take $\alpha<\xi/2$ small enough that $2\alpha<(D_0-\Delta)\lambda_0$. Descend from $Y_{l+1}=0$. If every column of $Y_{k+1}$ has weight at most $\lambda_0 n$, the equation $Y_k=E_{k+1}+CY_{k+1}$ first gives weight less than $\xi n$ for every column of $Y_k$. For $k\ge1$,

$$
(A+C)Y_k=E_k+Z_{k-1}.
$$

The ordinary singleton bound on $A$ now gives $(D_0-\Delta)\max_c |Y_{k,c}|\le\alpha n+|D|<2\alpha n$. Thus the $\lambda_0 n$ bound propagates. At $k=0$ the preliminary bound $|Y_{0,c}|<\xi n$ suffices. Indeed $(A+C)Y_0=(1+C^L)S$ is supported on $R_A^+$, so (6) for the **fixed** closure implies $Y_0$ is supported on $R_A$. By (4) it vanishes. This proves (7).
~~~~~

## Event 21

**File update · endpoint.md**

patch

~~~~~text
@@ -211 +211,103 @@
 The ordinary singleton bound on $A$ now gives $(D_0-\Delta)\max_c |Y_{k,c}|\le\alpha n+|D|<2\alpha n$. Thus the $\lambda_0 n$ bound propagates. At $k=0$ the preliminary bound $|Y_{0,c}|<\xi n$ suffices. Indeed $(A+C)Y_0=(1+C^L)S$ is supported on $R_A^+$, so (6) for the **fixed** closure implies $Y_0$ is supported on $R_A$. By (4) it vanishes. This proves (7).
+
+## 4. Reducing the number of surviving slices
+
+From now on $(u,v)$ denotes the fixed pair at the end of Section 2. For a filtered pair count its size $W$ as the sum of the weights of all binary-coordinate slices of $u$ along $B$ and of $v$ along $A$, using vertex blocks for the varying axis within a slice. Initially $W_0=o(n^2)$. Write $s$ for the total number of nonempty slices of these two kinds. Initially $s_0=o(n)$ since the block sizes are bounded. At each stage the $A$ support of the filtered $v$ and the $B$ support of the filtered $u$ each have at most $s$ vertices. Filtering by any polynomial in $C$ cannot create a new nonempty slice.
+
+Set $g_0(t)=1$. At stage $j$ use
+
+$$
+(u_j,v_j)=(g_j(C)u,g_j(C)v),
+$$
+
+and write $W_j,s_j$ for their counts. Stop if $s_j=0$ or $s_j\le n/(\log_2 n)^2$. If $s_j=0$, the conclusion $\Pi u=\Pi v=0$ already holds since all filters used below have constant term one. Otherwise put $m_j=n/s_j$. Every performed stage has $m_0\le m_j<(\log_2 n)^2$, with $m_0\to\infty$ along the sequence.
+
+There is a fixed $p\ge1$ such that the choice of $L$ in (7) satisfies
+
+$$
+1+\Delta^L\le M^p .
+$$
+
+Choose integers $K_*,B_*\ge2$ with
+
+$$
+K_*+p(K_*+B_*+1)\le K_* B_* ,
+$$
+
+for example $K_*=B_*=\lceil10(p+1)\rceil$. This order of choices permits an arbitrarily large $p$. Inductively suppose $W_j\le n^2 m_j^{K_*}$, true initially. Take
+
+$$
+M_j=m_j^{K_*+B_*+1},\qquad
+g_{j+1}(t)=g_j(t)(1+t^{L_j}),
+$$
+
+where $L_j$ is the common choice in (7) for $M=M_j$. The support $I'$ in (5) has size at most $s_j=n/m_j$ for either direction. Hence all slices of weight at most $nM_j$ disappear, and
+
+$$
+s_{j+1}\le W_j/(nM_j)\le n/m_j^{B_*+1},
+\qquad
+W_{j+1}\le (1+\Delta^{L_j})W_j\le n^2 m_j^{K_* B_*}.
+$$
+
+If $s_{j+1}>0$ then $m_{j+1}\ge m_j^{B_*}$, proving the inductive bound. Each nonempty step multiplies $\log m_j$ by at least $B_*$. The process therefore stops after $O(1+\log\log\log n)$ steps. In particular, writing $J_*$ for the stopping index, for each performed stage we have
+
+$$
+\deg g_{j+1}=\sum_{i=0}^j L_i=O(\log m_j).
+\tag{11}
+$$
+
+The statement applies even when $m_{j+1}$ jumps far beyond the stopping threshold. No upper bound on the weight of the final filtered pair is required.
+
+## 5. Short recurrences for the original controls
+
+Return to any one **original** slice $X$ of the pair fixed in Section 2, with $(A+C)X=S$ as in (5). Consider the control string $(C^k S)_c$, $0\le k\le H$, at a fixed third coordinate $c$. We prove it has vanishing control-record entropy in the sense of Section 8 of [the trajectory lemma](krylov.md), uniformly over the slice and the coordinate.
+
+Classify each $A$ vertex $a$ according to the first step at which the entire vertex slice of the opposite component $v$ is killed. Vertices already zero need no record. At stage $j$ the class that survives $g_j(C)$ and is killed by $g_{j+1}(C)$ has size at most $s_j$. Indeed each surviving vertex has a surviving binary-coordinate slice. Since $S$ is a slice of $Qv$ and $Q$ acts on $B,C$ only, one has
+
+$$
+g_{j+1}(C) S(a,:)=0
+$$
+
+at each vertex in this class. This equality holds for every coordinate in its block. Consequently the scalar strings of $(C^k S)_c$ there obey a common monic recurrence of degree $\deg g_{j+1}$. This follows by multiplying the equality by $C^i$ and taking coordinate $c$ for successive $i$. There are at most $n/(\log_2 n)^2$ surviving vertices at termination, on which we impose no recurrence. The same statements hold with $A,B$ interchanged.
+
+The record estimate in Section 8 now gives an entropy bound on either side of the original graph of
+
+$$
+\sum_{j<J_*}\left[H_2(1/m_j)+O(\log m_j/m_j)\right]
+ +H_2(1/(\log_2 n)^2)+O(1/\log n)=o(1).
+\tag{12}
+$$
+
+The sum tends to zero since $m_0\to\infty$ and $m_{j+1}\ge m_j^{B_*}$ whenever both terms occur. The bound is uniform even if the stopping test succeeds initially, in which case the sum is empty. The number of possible class specifications is $2^{o(n)}$. One may specify all counts $s_j$ and all polynomials $g_{j+1}$, with at most $O(1+\log\log\log n)$ stages and degrees $O(\log\log n)$. Membership of individual vertices is accounted for by the entropy terms in (12). All controls are supported on the fixed $R_A^+$ of size $o(n)$. The same method works on the repaired graph componentwise, since the recurrence is binary and the repair adds only $O(\log n)$ possible control locations. Crucially the estimate concerns the original $S$, with no dense local maps from (8) applied to its strings.
+
+## 6. The third-axis projection vanishes
+
+Fix a sufficiently small constant $\theta>0$ and an original slice $X$ as above. At any coordinate $c$ with $|X_c|\le\theta n$, set
+
+$$
+y_k=(C^k X)_c,\qquad 0\le k\le H+1 .
+$$
+
+Then $y_{k+1}=A y_k+(C^k S)_c$ and $y_{H+1}=y_1$ since $C^{H+1}=C$. The first vector $y_0$ has support at most $\theta n$ and $y_1$ has support at most $d\theta n+o(n)$. We can therefore start the controlled trajectory at $y_0$ and end at zero by adding $y_1$ to the last control, using the states $y_0,\ldots,y_H,0$. The extra controls have entropy as small as desired by taking $\theta$ sufficiently small after fixing the density threshold. The string of the other controls has entropy $o(1)$ by (12). The maximum fraction of controlled vertices at any one time is also small enough. The time bound is satisfied by $H<\tfrac14\log_2 n$.
+
+The entropy exclusion forces every state to have support less than $\alpha n$. In particular
+
+$$
+|(\Pi X)_c|=|y_0+y_H|\le(\theta+\alpha)n<\xi n.
+$$
+
+Since $A\Pi X=\Pi S$ is supported on $R_A^+$, singleton counting outside that neighborhood forces $(\Pi X)_c$ to be supported on $R_A$. This holds for every light coordinate of the slice.
+
+Each original slice has weight $o(n^2)$ uniformly, by the total weight bound **before** the polynomial filters. Hence there are $o(n)$ coordinates $c$ with $|X_c|>\theta n$. Outside $R_A$, every binary row of $\Pi X$ is a word of $\ker C$ supported on these $o(n)$ coordinates. Linear distance of $\ker C$ makes it zero. Thus $\Pi X$ is entirely supported on $R_A$, and (4) makes it zero. Applying the symmetric argument to every original slice of $v$ gives
+
+$$
+\Pi u=\Pi v=0.
+$$
+
+By the detection argument in Section 1 the commuting error is a stabilizer. This contradicts the assumed nontrivial sequence. A failure of the lower bound $\Omega(n^2)$ would have supplied just such a sequence, so the lower bound follows.
+
+For the matching upper bound choose nonzero bit kernel words $a\in\ker A$ and $c\in\ker C$ and a bit coordinate $b$ outside $\operatorname{im}B$, meaning its unit vector $e_b$ lies outside that image. Such a coordinate exists by the positive bit kernel dimension. The pair $u=a\otimes e_b\otimes c$, $v=0$ commutes. Its $u$ component cannot be $Qw$ since applying $\Pi$ would give $u=B\Pi w$. It has weight $O(n^2)$, proving the theorem.
+
+## 7. Dependencies of constants
+
+Fix the circuit family first. Choose $g$, then local distance and product-expansion constants, then $d$ large enough for the thin-strip contraction, the inverse bound and $D_*>\Delta$. Fix the port matrices and $\xi$ from (3). Choose $\lambda_0,\alpha$ as in Section 3, require the trajectory property at density $\alpha/e$ before repair, and fix $\theta$ small enough for the final entropy test. The constants in the local assertion now determine $p$ and hence $K_*,B_*$. No choice of circuit degree or local recovery speed depends on these later exponents. All degrees and local dimensions are fixed independently of $n$.
~~~~~

## Event 22

**File update · endpoint.md**

patch

~~~~~text
@@ -86,3 +86,3 @@
 
-Importantly, if $\Pi u=\Pi v=0$, then (1) is a stabilizer, by taking $w=P^{-1}v$ on the image summand. Indeed $P,Q$ commute and $P$ reverses parity. This detection criterion needs no separation between $A$ and $B$.
+If $\Pi u=\Pi v=0$, then the commuting pair is a stabilizer, by taking $w=P^{-1}v$ on the image summand. Indeed $P,Q$ commute and $P$ reverses parity. This detection criterion needs no separation between $A$ and $B$.
 
@@ -161,10 +161,10 @@
 
-To prove this, let $H_X=\{c:t_c>\xi n\}$. If empty we are done by (6). Otherwise $|H_X|\le M/\xi$. Put $\lambda=\Delta/D_*<1$ and let $T$ be the radius-$r$ neighborhood of $H_X$ in the third graph, where $r=\lceil 3\log_{1/\lambda} M\rceil$. Summing (6) over sites of distance greater than $j$ gives
+To prove this, close the **current** set $I'$ by the rule in Section 2 to obtain $R'$ of size at most $2n/m$. This step keeps the controls small even if the original $R_A$ is much larger than $I'$. Denote by $t'_c$ the support count outside $R'$ and by $H_X=\{c:t'_c>\xi n\}$ the heavy sites. Estimate (6) holds with $t'$ because the right-hand side of (5) is supported on $I'$. We have $|H_X|\le M/\xi$. Put $\lambda=\Delta/D_*<1$ and let $T$ be the radius-$r$ neighborhood of $H_X$ in the third graph, where $r=\lceil 3\log_{1/\lambda} M\rceil$. Summing (6) for the current closure over sites of distance greater than $j$ gives
 
 $$
-\sum_{\operatorname{dist}(c,H_X)>j} t_c
-\le\lambda\sum_{\operatorname{dist}(c,H_X)>j-1}t_c\qquad(j\ge1).
+\sum_{\operatorname{dist}(c,H_X)>j} t'_c
+\le\lambda\sum_{\operatorname{dist}(c,H_X)>j-1}t'_c\qquad(j\ge1).
 $$
 
-Therefore $|T|\le (M/\xi)(1+\Delta)^r=M^{O(1)}=o(n)$ and $\sum_{c\notin T}t_c\le n/M^2$. This accounts only for the support outside the fixed closure. To keep the controls small even if $R_A$ is much larger than $I'$, we next repeat the argument with the **current** closure $R'$ generated from $I'$ by the same rule as in Section 2. This gives $|R'|\le 2n/m$. In (6) we may use $R'$ in place of $R_A$, since the right-hand side of (5) is supported on $I'$. Use the resulting $T$ and exterior counts in what follows, with $T=\varnothing$ if there are no heavy sites. We have shown that the union of $A$ supports of all $X_c$ for $c\notin T$ is contained in a set $D$ of size at most $2n/m+n/M^2$, containing $I'$.
+Therefore $|T|\le (M/\xi)(1+\Delta)^r=M^{O(1)}=o(n)$ and $\sum_{c\notin T}t'_c\le \lambda^r nM\le n/M^2$. If there are no heavy sites then $T=\varnothing$ and all $t'_c=0$ by (6). The set $D$ obtained by adjoining to $R'$ the $A$ supports of all $X_c$ for $c\notin T$ thus has size at most $2n/m+n/M^2$ and contains $I'$.
~~~~~

## Event 23

**File add · check_endpoint.py**

patch

~~~~~text
"""Exact finite algebra checks for endpoint.md. Standard-library Python 3.10+.

These are identities for tiny operators, independent of the asymptotic
expansion and probability estimates. Rows are packed binary integers.
"""
from itertools import combinations


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def xor(items):
    value = 0
    for item in items:
        value ^= item
    return value


def eye(n):
    return tuple(1 << i for i in range(n))


def add(*matrices):
    return tuple(xor(rows) for rows in zip(*matrices, strict=True))


def mul(a, b):
    return tuple(xor(b[j] for j in bits(row)) for row in a)


def vec(a, x):
    return sum(((row & x).bit_count() & 1) << i for i, row in enumerate(a))


def kron(a, b):
    return tuple(xor(y << (len(b) * i) for i in bits(x)) for x in a for y in b)


def direct_sum(blocks):
    rows = []
    for block in blocks:
        offset = len(rows)
        rows.extend(row << offset for row in block)
    return tuple(rows)


def adjacency(ports, nbits):
    left = tuple(sum(((r >> k) & 1) << (i + nbits)
                     for i, r in enumerate(ports)) for k in range(nbits))
    return left + tuple(ports)


def powers(a, length):
    p = [eye(len(a))]
    for _ in range(length):
        p.append(mul(a, p[-1]))
    return p


def annihilator(a, p):
    aa = powers(a, p.bit_length() - 1)
    return add(*(aa[i] for i in bits(p)))


def product(p, q):
    return xor(p << i for i in bits(q))


def mat_factor(target, observation):
    """Solve target = answer * observation by row elimination, or return None."""
    basis = {}

    def reduce(row, coeff):
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                break
            b, c = basis[pivot]
            row ^= b
            coeff ^= c
        return row, coeff

    for i, row in enumerate(observation):
        r, w = reduce(row, 1 << i)
        if r:
            basis[r.bit_length() - 1] = (r, w)
    answer = []
    for row in target:
        r, w = reduce(row, 0)
        if r:
            return None
        answer.append(w)
    return tuple(answer)


def inverse_terms():
    # The strip contains bit 0 and check 0 (coordinate 4).
    # Read at bit 1 to recover check 0. Read at check 0,
    # correcting for C times the recovered symbol, to recover bit 0.
    return (16, 0, 0, 0, 2, 0), (2, 0, 0, 0, 0, 0)


def check_double(a, c):
    n, k = len(a), len(c)
    f, z = eye(n), eye(k)
    identity = eye(n * n * k)
    aa = kron(kron(a, f), z)
    bb = kron(kron(f, a), z)
    cc = kron(kron(f, f), c)
    p, q = add(aa, cc), add(bb, cc)
    j0, j1 = inverse_terms()
    ja0 = kron(kron(j0, f), z)
    ja = add(ja0, kron(kron(j1, f), c))
    jb = add(kron(kron(f, j0), z), kron(kron(f, j1), c))
    strip = (1, 0, 0, 0, 16, 0)
    sa, sb = kron(kron(strip, f), z), kron(kron(f, strip), z)
    assert mul(ja, mul(p, sa)) == sa and mul(jb, mul(q, sb)) == sb
    assert mul(ja0, mul(p, sa)) != sa  # omitting the C correction fails
    assert mul(ja, jb) == mul(jb, ja)
    ra, rb = add(identity, mul(ja, p)), add(identity, mul(jb, q))
    ta, tb = add(identity, mul(p, ja)), add(identity, mul(q, jb))
    fu, fv, fw = mul(tb, ra), mul(ta, rb), mul(ra, rb)
    for op in (fu, fv, fw):
        assert mul(op, op) == op
        assert mul(op, cc) == mul(cc, op)
    assert mul(fu, q) == mul(q, fw) and mul(fv, p) == mul(p, fw)
    assert mul(p, fu) == mul(mul(ta, tb), p)
    assert mul(q, fv) == mul(mul(ta, tb), q)
    assert not any(mul(ja, mul(p, fu))) and not any(mul(jb, mul(q, fv)))
    assert not any(mul(fu, sa)) and not any(mul(fv, sb))
    assert any(mul(tb, sa))  # using just the B projection is insufficient
    print("Double projections: operator identities on", len(identity), "coordinates")
    print("Negative controls: omitted C correction and single projection both fail")


def check_coefficient_identities(a, c, ell, mask, maps):
    """Verify (8)-(10) for every input by matrix equalities on A tensor C."""
    n, m = len(a), len(c)
    ac = kron(a, eye(m))
    cc = kron(eye(n), c)
    s = add(ac, cc)
    pc = powers(c, ell + 1)
    f = kron(eye(n), add(pc[0], pc[ell]))
    coeff = []
    for i in range(ell + 2):
        mi = kron(eye(n), maps[i])
        terms = [mi]
        for k in range(i + 1, ell + 2):
            t = kron(eye(n), mul(maps[k], pc[k - 1 - i]))
            terms.append(mul(t, s))
        coeff.append(add(*terms))
    y = [None] * (ell + 3)
    y[-1] = (0,) * (n * m)
    for i in reversed(range(ell + 2)):
        y[i] = add(mul(ac, y[i + 1]), coeff[i])
    assert y[0] == f
    e = [None] + [add(y[i - 1], mul(cc, y[i])) for i in range(1, ell + 3)]
    assert e[-1] == coeff[-1]
    for i in range(2, ell + 3):
        assert mul(ac, e[i]) == add(e[i - 1], coeff[i - 2], mul(cc, coeff[i - 1]))
    assert mul(ac, e[1]) == add(mul(f, s), mul(cc, coeff[0]))
    for i in range(1, ell + 2):
        assert mul(s, y[i]) == add(e[i], coeff[i - 1])
    # Each coefficient receives only exterior data or the syndrome,
    # even when the inferred maps are dense.
    exterior = kron(eye(n), tuple(0 if mask >> i & 1 else 1 << i for i in range(m)))
    for z in coeff:
        for a_site in range(n):
            rows = slice(a_site * m, (a_site + 1) * m)
            assert mat_factor(z[rows], exterior[rows] + s[rows]) is not None
    return any(mul(cc, coeff[0]))


def check_factor(a, c):
    m = len(c)
    pc = powers(c, 9)
    masks = [sum(1 << i for i in s) for k in range(4)
             for s in combinations(range(m), k)]
    n_ok = n_bad = checks = 0
    mixed = False
    for ell in (2, 4, 8):
        by_size = set()
        for mask in masks:
            obs = tuple(0 if mask >> i & 1 else row
                        for p in pc[:ell + 2] for i, row in enumerate(p))
            f = add(pc[0], pc[ell])
            w = mat_factor(f, obs)
            if w is None:
                n_bad += 1
                continue
            n_ok += 1
            assert mul(w, obs) == f
            if mask.bit_count() in by_size:
                continue
            by_size.add(mask.bit_count())
            maps = [tuple((row >> (j * m)) & ((1 << m) - 1) & ~mask for row in w)
                    for j in range(ell + 2)]
            mixed |= check_coefficient_identities(a, c, ell, mask, maps)
            checks += 1
    assert n_bad > 0 and n_ok > 0 and mixed
    # All coordinates hidden would falsely force the kernel projection to vanish.
    assert mat_factor(add(pc[0], pc[8]), (0,) * m) is None
    print("Observation factorizations:", n_ok, "valid,", n_bad, "rejected")
    print("Equations (8)-(10):", checks, "operator tests on", len(a) * len(c), "coordinates")
    print("Negative controls: fully hidden kernel and dropped C Z_0 are detected")


def check_control_strings(a, blocks):
    c = direct_sum(blocks)
    cc = powers(c, 9)
    pi = add(cc[0], cc[8])
    assert cc[1] == cc[9] and mul(pi, pi) == pi and any(pi)
    n, m = len(a), len(c)
    b = kron(a, eye(m))
    shift = kron(eye(n), c)
    q = add(b, shift)
    # Three vectors of exact generalized heights 2, 4 and >4, followed by
    # one nonzero kernel vector. Put each on a separate A and one common B site.
    seeds = []
    base = 0
    for block, lo, hi in zip(blocks, (1, 2, 4), (2, 4, 8), strict=True):
        pc = powers(block, hi)
        x = next(x for x in range(1, 1 << len(block))
                 if vec(pc[lo], x) != x and vec(pc[hi], x) == x)
        seeds.append(x << base)
        base += len(block)
    seeds.append(next(x for x in eye(m) if vec(pi, x)) )
    seeds[-1] = vec(pi, seeds[-1])
    g = 1
    stages = []
    killed = []
    for height in (2, 2, 4):
        g = product(g, 1 ^ (1 << height))
        stages.append(g)
        killed.append([i for i, x in enumerate(seeds) if vec(annihilator(c, g), x) == 0])
    assert killed == [[0], [0, 1], [0, 1, 2]]
    assert vec(annihilator(c, 1 ^ (1 << 4)), seeds[2])  # last filter alone fails
    count = 0
    for i, x in enumerate(seeds[:3]):
        s = vec(q, x)
        series = [s]
        for _ in range(16):
            series.append(vec(shift, series[-1]))
        polynomial = stages[i]
        ell = polynomial.bit_length() - 1
        for start in range(len(series) - ell):
            assert xor(series[start + j] for j in bits(polynomial)) == 0
            count += n * m
    # Closing at the last step with y_1 is necessary when C has nonzero spectrum.
    for x in eye(n * m):
        s = vec(q, x)
        y = [x]
        s_k = s
        for _ in range(9):
            y.append(vec(b, y[-1]) ^ s_k)
            s_k = vec(shift, s_k)
        assert y[1] == y[9]
        assert not (y[9] ^ y[1])
    assert any(shift)
    print("Killed vertex classes:", killed, "with one kernel survivor")
    print("Scalar recurrence windows:", count, "closure inputs:", n * m)
    print("Negative control: using only the last filter misses a previously filtered class")


def main():
    a = adjacency([0b0011, 0b1110], 4)
    blocks = (adjacency([1], 1), adjacency([0b011, 0b110], 3),
              adjacency([0b001, 0b111, 0b100], 3))
    c = direct_sum(blocks)
    check_double(a, c)
    check_factor(a, c)
    check_control_strings(a, blocks)
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
~~~~~

## Event 24

**Command and output**

command

~~~~~text
nice -n 19 python3 - < check_endpoint.py
~~~~~

output

~~~~~text
Double projections: operator identities on 468 coordinates
Negative controls: omitted C correction and single projection both fail
Observation factorizations: 1131 valid, 3 rejected
Equations (8)-(10): 12 operator tests on 78 coordinates
Negative controls: fully hidden kernel and dropped C Z_0 are detected
Killed vertex classes: [[0], [0, 1], [0, 1, 2]] with one kernel survivor
Scalar recurrence windows: 2886 closure inputs: 78
Negative control: using only the last filter misses a previously filtered class
PASS
~~~~~

## Event 25

**Coordinating assistant message**

message

~~~~~text
PC‑90195 的完整证明稿已经接上最后一步，结论是存在常数码率、距离 \(\Theta(N^{2/3})\) 的二元 XYZ 乘积码族。三份交叉复核目前没有发现致命缺口，指出的几处表述和控制预算细节已补入。现在正在远端做代数测试和反例检查。这是候选存在性证明，尚未经独立专家确认。
~~~~~

## Event 26

**File add · check_circuit.py**

patch

~~~~~text
"""Finite binary algebra checks for circuit.md. Python 3.10+, no dependencies.

Rows are integer bitsets. Toy sizes deliberately do not model the
asymptotic expansion constants used in the proof.
"""

from itertools import combinations, product
from random import Random


def xor(values):
    v = 0
    for a in values:
        v ^= a
    return v


def indices(x):
    while x:
        bit = x & -x
        yield bit.bit_length() - 1
        x ^= bit


def combine(row, mat):
    return xor(mat[j] for j in indices(row))


def apply(mat, x):
    return sum(((x & row).bit_count() & 1) << i for i, row in enumerate(mat))


def tr(mat, n):
    result = [0] * n
    for j, row in enumerate(mat):
        for i in indices(row):
            result[i] |= 1 << j
    return result


def identity(n):
    return [1 << j for j in range(n)]


def mult(a, b):
    return [combine(x, b) for x in a]


def plus(a, b):
    assert len(a) == len(b)
    return [x ^ y for x, y in zip(a, b)]


def power(a, t):
    y = identity(len(a))
    while t:
        if t & 1:
            y = mult(y, a)
        a = mult(a, a)
        t >>= 1
    return y


def rank(mat):
    piv = {}
    for r in mat:
        while r:
            j = r.bit_length() - 1
            if j not in piv:
                piv[j] = r
                break
            r ^= piv[j]
    return len(piv)


def diag(a, width, b):
    return a + [x << width for x in b]


def split(a, width, b):
    return [x | (y << width) for x, y in zip(a, b)]


def unipotent(size):
    i = identity(size)
    return i + [x | (x << size) for x in i]


def binary(field):
    blocks = [(0, 0), (1, 2), (2, 3), (3, 1)]
    return [sum(blocks[a][i] << (2*j) for j, a in enumerate(row))
            for row in field for i in range(2)]


def fprod(x, y):
    # Polynomial-basis multiplication modulo X^2 + X + 1.
    a = ((y & 1) * x) ^ ((y >> 1) * (x << 1))
    return a ^ (7 if a & 4 else 0)


def dot(row, values):
    return xor(fprod(a, b) for a, b in zip(row, values))


def pack(values):
    return sum(a << (2*i) for i, a in enumerate(values))


def next_power(t):
    return 1 << (t - 1).bit_length()


def make(p, lower):
    r, k = 2 * len(lower), 2 * len(p[0])
    b = k + 2*r
    u = unipotent(r)
    p2 = binary(p)
    l2 = binary(lower)
    m = plus(identity(r), l2)
    h0 = split(p2, k, m) + [x << (k+r) for x in identity(r)]
    h = mult(mult(u, h0), diag(identity(k), k, u))
    ht = tr(h, b)
    c = [a << b for a in ht] + h
    # Evaluate both sides of (4) directly.
    gram = mult(h, ht)
    ut = tr(u, 2*r)
    b0 = plus(mult(p2, tr(p2, k)), mult(m, tr(m, r)))
    mt = tr(m, r)
    conjugated = mt + split(plus(b0, mt), r, m)
    assert mult(mult(ut, gram), ut) == conjugated
    assert rank(gram) == 2*r
    assert rank(c) == 4*r
    # The nilpotence index of a strictly lower triangular matrix is at
    # most the number of gate symbols. Find its actual value in this test.
    index = 1
    tmp = l2
    while any(tmp):
        tmp = mult(tmp, l2)
        index += 1
    assert index <= r//2
    big = next_power(4*index)
    proj = plus(identity(len(c)), power(c, big))
    assert not any(mult(c, proj)) and not any(mult(proj, c))
    assert mult(proj, proj) == proj and rank(proj) == k
    # Independent GF(4) generation of all kernel words.
    distance = len(c)
    smallest = None
    for msg in product(range(4), repeat=k//2):
        w = []
        for row, inputs in zip(lower, p):
            w.append(dot(inputs, msg) ^ dot(row[:len(w)], w))
        z = pack([*msg, *w, *w])
        assert apply(h, z) == 0 and apply(c, z) == 0
        assert apply(proj, z) == z
        if z and z.bit_count() < distance:
            distance = z.bit_count()
            smallest = z
    assert smallest
    return c, big, distance, smallest


def observability(c, h, tmask):
    n = len(c)
    mat = identity(n)
    observations = []
    for i in range(h+2):
        if i == h:
            target = plus(mat, identity(n))
        observations.extend(x for j, x in enumerate(mat) if not tmask >> j & 1)
        mat = mult(mat, c)
    base = rank(observations)
    return base == rank(observations + target), n-base


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for a, b in product(range(4), repeat=2):
        assert apply(binary([[a]]), b) == fprod(a, b)
    print("Binary field multiplication pairs", 16)
    rng = Random(90195)
    runs = inputs = checks = nontrivial = negative = 0
    # Exhaust every P,L with one input, two gates, and arbitrary
    # coefficient on the one possible strictly lower entry.
    for a, b, f in product(range(4), repeat=3):
        c, h, distance, bad = make([[a], [b]], [[0, 0], [f, 0]])
        runs += 1
        inputs += 4
        for weight in range(min(3, distance)):
            for supp in combinations(range(len(c)), weight):
                ok, dim = observability(c, h, sum(1 << j for j in supp))
                assert ok
                checks += 1
                nontrivial += dim > 0
        ok, dim = observability(c, h, bad)
        assert not ok and dim > 0  # Contains an actual kernel word.
        negative += 1
    print("All two-gate one-input circuits", runs)
    print("Global observability tests on small erased sets", checks)
    print("Cases with a nonzero invisible orbit", nontrivial)
    print("Rejected sets containing a kernel support", negative)
    fast = effective = 0
    for trial in range(110):
        n = rng.randrange(1, 5)
        s = rng.randrange(3, 13)
        p = [[rng.randrange(4) for _ in range(n)] for _ in range(s)]
        lower = [[rng.randrange(4) if j < i else 0 for j in range(s)]
                 for i in range(s)]
        c, h, distance, bad = make(p, lower)
        inputs += 4**n
        runs += 1
        # Scan a local observed example, permitting an orbit to stay on
        # its erased coordinates. Search for the first admissible h.
        for bit in (0, len(c)-1, rng.randrange(len(c))):
            support = 0
            x = 1 << bit
            for _ in range(h+2):
                support |= x
                x = apply(c, x)
            if support.bit_count() >= distance:
                continue
            l = 1
            while True:
                ok, dim = observability(c, l, support)
                if ok:
                    break
                l *= 2
                assert l <= h
            assert dim > 0
            fast += l < h
            effective += 1
    print("Seeded local tests with nonzero erased orbit", effective)
    print("Strictly shorter local heights found", fast)
    assert fast and effective
    print("Total Gram and projection tests", runs)
    print("Direct GF(4) kernel words including zero", inputs)
    print("PASS")


if __name__ == "__main__":
    main()
~~~~~

## Event 27

**Command and output · 05:36:12–05:36:21 UTC**

command

~~~~~text
date -u; nice -n 19 python3 -IB -Werror check_circuit.py; nice -n 19 python3 -IB -Werror check_strips.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 05:36:12 UTC 2026
Binary field multiplication pairs 16
All two-gate one-input circuits 64
Global observability tests on small erased sets 10324
Cases with a nonzero invisible orbit 42
Rejected sets containing a kernel support 64
Seeded local tests with nonzero erased orbit 0
Strictly shorter local heights found 0
Traceback (most recent call last):
  File "check_circuit.py", line 241, in <module>
    main()
  File "check_circuit.py", line 234, in main
    assert fast and effective
           ^^^^^^^^^^^^^^^^^^
AssertionError
Rank-one inverse maps: 135168
Total probability: 1
Maximum mean block cost per single input: 403/4140
Proved upper bound per single input: 2/11
Tue Dec 29 05:36:21 UTC 2026
~~~~~

## Event 28

**File update · check_circuit.py**

patch

~~~~~text
@@ -213,5 +213,10 @@
         # its erased coordinates. Search for the first admissible h.
-        for bit in (0, len(c)-1, rng.randrange(len(c))):
+        # The final gate has no successor in L. Its duplicated check
+        # vector is a 1-eigenvector of the Gram matrix by (4). Probe its
+        # two-cycle as well as generic individual coordinate orbits.
+        last_pair = (1 << (len(c)-1)) | (1 << (len(c)-1-2*s))
+        assert apply(c, apply(c, last_pair)) == last_pair
+        for init in (1, 1 << (len(c)-1), 1 << rng.randrange(len(c)), last_pair):
             support = 0
-            x = 1 << bit
+            x = init
             for _ in range(h+2):
~~~~~

## Event 29

**Command and output · 05:37:08–05:37:14 UTC**

command

~~~~~text
date -u; nice -n 19 python3 -IB -Werror check_circuit.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 05:37:08 UTC 2026
Binary field multiplication pairs 16
All two-gate one-input circuits 64
Global observability tests on small erased sets 10324
Cases with a nonzero invisible orbit 42
Rejected sets containing a kernel support 64
Seeded local tests with nonzero erased orbit 99
Strictly shorter local heights found 99
Total Gram and projection tests 174
Direct GF(4) kernel words including zero 9096
PASS
Tue Dec 29 05:37:14 UTC 2026
~~~~~

## Event 30

**Command and output · 05:40:33–05:40:42 UTC**

command

~~~~~text
set -e
date -u
python3 --version
for t in circuit endpoint local strips; do nice -n 19 python3 -IB -Werror check_${t}.py > ${t}_checks.txt; cat ${t}_checks.txt; done
date -u
~~~~~

output

~~~~~text
Tue Dec 29 05:40:33 UTC 2026
Python 3.12.3
Binary field multiplication pairs 16
All two-gate one-input circuits 64
Global observability tests on small erased sets 10324
Cases with a nonzero invisible orbit 42
Rejected sets containing a kernel support 64
Seeded local tests with nonzero erased orbit 99
Strictly shorter local heights found 99
Total Gram and projection tests 174
Direct GF(4) kernel words including zero 9096
PASS
Double projections: operator identities on 468 coordinates
Negative controls: omitted C correction and single projection both fail
Observation factorizations: 1131 valid, 3 rejected
Equations (8)-(10): 12 operator tests on 78 coordinates
Negative controls: fully hidden kernel and dropped C Z_0 are detected
Killed vertex classes: [[0], [0, 1], [0, 1, 2]] with one kernel survivor
Scalar recurrence windows: 2886 closure inputs: 78
Negative control: using only the last filter misses a previously filtered class
PASS
D,E decompositions 65536 exact rho 1/4
D,E^perp decompositions 65536 exact rho 1/4
D^perp,E decompositions 65536 exact rho 1/4
Four simultaneous rank-one center tests 65536
Rejected singleton perturbations 16
PASS
Rank-one inverse maps: 135168
Total probability: 1
Maximum mean block cost per single input: 403/4140
Proved upper bound per single input: 2/11
Tue Dec 29 05:40:42 UTC 2026
~~~~~

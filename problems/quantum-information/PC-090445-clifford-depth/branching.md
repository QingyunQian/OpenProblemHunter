# Three propagated Pauli operators requiring large corrections

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result for [PC-90445](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533).** Consider an arbitrary linear-size Clifford encoder of a constant-rate, linear-distance stabilizer family. Propagate one single-qubit Pauli through a two-qubit gate, writing the result as a product on the two output wires. Propagate the input Pauli and the two output factors separately to the end of the encoding. We prove that $\Omega(n)$ gates must have a choice of input for which **all three** resulting Paulis require correction weight at least $n/(\log n)^2$. The corresponding input coefficient functionals have rank $2k-o(n)$ on logical Paulis. More generally the bound holds above any threshold $t=o(n/\log n)$. It is complementary to the [mixed-relation bound](thresholds.md). A relation with all three weights above $t$ is invisible to the mixed-relation test at that threshold.

## 1. A three-symbol convention

Use $S,N,H,\mathcal L,\delta$ as in [the threshold argument](thresholds.md). In particular $\delta(p)=\operatorname{dist}(p,N)$ measures the minimum weight of any Pauli with the same syndrome as the propagated $p$. Work in the binary Pauli space, so all signs play no role.

On each wire use three **formal** coordinates $X,Y,Z$. A single symbol at a gate input is taken by its Clifford to one or two nonidentity symbols at the output, one on each occupied wire. Extend this substitution by binary linearity, without simplifying $X+Y+Z=0$ at intermediate wires. The interpretation of the formal coordinates as actual Paulis intertwines the substitution with Clifford propagation, since it does so on each of the three symbols. Initialize logical inputs using just $X,Z$. Thus every formal coefficient at every time is a well-defined linear functional on $\mathcal L$.

As in the threshold argument let $p_i$ be the final propagated value of each term. A one-term substitution gives $p_0=p_1$, hence zero label defect. Every other substitution has

$$
p_0+p_1+p_2=0 .
\tag{1}
$$

There are at most four such triples per two-qubit gate. To check this, look at the nondegenerate two-dimensional symplectic plane of one input wire after the gate. Projection of this plane to the two output wires gives two binary two-by-two matrices whose determinants add to one, by preservation of the symplectic form. Exactly one projection has rank two and the other has rank zero or one. In either case a nonzero input maps to just one wire. Thus at most two of the three symbols on each input wire give triples. One-qubit gates give none.

Fix $1\le t<d/3$, where $d$ is the distance. A term with $\delta\le t$ is small. Partition the triples according to whether they have zero, one or two, or three large terms. Call the middle set $\mathcal E$ and the last set $\mathcal T$. The proof of Theorem 1 in [the threshold argument](thresholds.md) applies verbatim with three symbols, with $3t<d$ and at most two small corrections per mixed relation. Write $f_j$ for the formal input coefficient at relation $j$. For $e\in\mathcal E$ let $R_e$ be the sum of its small corrections and $\Lambda_e$ the sum of its small logical labels. Then

$$
\sum_{e\in\mathcal E} f_e(x)\Lambda_e=x,\qquad
\left[\sum_{e\in\mathcal E} f_e(x) R_e\right]_{N/S}=x,\qquad
|R_e|\le2t .
\tag{2}
$$

The second expression includes membership of the sum in $N$. In particular $|\mathcal E|\ge2k+\lceil d/(2t)\rceil-1$.

## 2. The incidence equations

Use each distinct large propagated Pauli as a vertex and add one auxiliary vertex $0$. Each mixed triple gives an edge in a multigraph. If there are two large terms use their two vertices. If there is one large term, connect it to $0$. Let $\partial$ be the edge incidence matrix over the binary field, omitting row $0$. Each triple $j\in\mathcal T$ supplies a separate column $B_j$ consisting of the incidences of its three large terms, in the same rows. Write $F_{\mathcal E}(x),F_{\mathcal T}(x)$ for the respective vectors of formal input coefficients. Then

$$
\partial F_{\mathcal E}(x)=B F_{\mathcal T}(x).
\tag{3}
$$

Indeed at each gate record the change in the vector of formal coefficients grouped by the propagated Pauli, retaining only large vertices. A one-term substitution changes nothing. A triple adds its incidences times its input coefficient. Initially all nonzero coefficients are on propagated logical Paulis of syndrome zero. Finally every single-qubit Pauli has correction weight at most one. Thus the total change is zero, proving (3).

On any graph cycle of length $l$ the sum of the actual small Pauli terms is zero. To see this, sum (1) over the edges of the cycle and cancel the large terms, taking $0$ to denote the identity. Hence the sum of the $R_e$ has zero syndrome. If $2tl<d$, this sum is in $S$, and the $\Lambda_e$ also sum to zero. This includes cycles of length two made from parallel edges.

## 3. A partition with few boundary edges

Set $m=|\mathcal E|$. For $k>0$ we have $m>0$ by (2). For $0<\eta<1$ put

$$
L=1+\left\lceil\frac{\log(2m)}{\log(1+\eta)}\right\rceil .
$$

Delete at most $2\eta m$ edges so that each remaining component has a spanning tree of radius at most $L$ from some vertex. In the current remaining multigraph, pick a nonisolated vertex and grow balls about it. Use the sum of degrees in this current graph as volume. Some ball of radius at most $L$ has at most $\eta$ times its volume in edges leaving it, since otherwise each next ball increases volume by a factor greater than $1+\eta$, starting at volume at least one. Delete the crossing edges, retain the ball with its breadth-first tree and recurse outside. The sum of the ball volumes at the times of their extraction is at most $2m$ and each deleted edge is counted only once. Isolated vertices need no deletions.

## 4. Recovering the logical Pauli from the large triples

Suppose

$$
2t(2L+1)<d.
\tag{4}
$$

Restrict $\mathcal L$ to the common kernel $\mathcal L'$ of the coefficients of the deleted edges. It has dimension at least $2k-2\eta m$. Choose one root in each component, using $0$ for the component containing the auxiliary vertex. Replacing an original root by $0$ can double that component's tree radius. For other components keep the radius-$L$ root. Define $u_v$ and $a_v$ by summing $R_e$ and $\Lambda_e$ along the tree path from the selected root to $v$, so $u_0=a_0=0$ and $|u_v|\le4tL$.

Every fundamental cycle has length at most $2L+1$, since the tree diameter bound is independent of the selected root. By Section 2 and (4), for each retained edge $e=vw$,

$$
R_e+S=u_v+u_w+S,\qquad
\Lambda_e=a_v+a_w .
$$

For each $j\in\mathcal T$ put $R'_j=\sum_{v\in j}u_v$ and $\Lambda'_j=\sum_{v\in j}a_v$. Substituting (3) into (2) gives the two identities

$$
\Lambda' F_{\mathcal T}(x)=x,\qquad
[R' F_{\mathcal T}(x)]_{N/S}=x\quad(x\in\mathcal L'),\qquad
|R'_j|\le12tL .
\tag{5}
$$

In particular the original coefficient map $F_{\mathcal T}$ has rank at least $2k-2\eta m$. Its restriction to $\mathcal L'$ has minimum nonzero weight at least $\lceil d/(12tL)\rceil$.

There is also a check matrix with column weights at most three on these coefficients. Sum the rows of $B$ within each component, discarding the component of $0$, to obtain $\bar B$. Then $\bar B F_{\mathcal T}(x)=0$ for $x\in\mathcal L'$ since the edges in (3) cancel inside their components. In fact $\bar Bz=0$ implies $H R' z=0$ for any $z$. For this, the path equations for the syndromes give $Hu_v=H(v+\operatorname{root}(v))$. The three vertices of every large triple sum to zero, so only their root syndromes remain. They cancel by $\bar B z=0$ and $H0=0$. This assertion bounds column weights only. No claim of bounded row weights or distance for the entire kernel of $\bar B$ is needed.

## 5. Consequences

For a linear-size, constant-rate, linear-distance family, $m=O(n)$. If $1\le t=o(n/\log n)$, choose $\eta\to0$ slowly enough that $t\log n/\eta=o(n)$. Then (4) holds eventually and (5) gives rank $2k-o(n)$ on the large triples. There are at least $k/2-o(n)$ distinct two-qubit gates carrying such triples. At $t=n/(\log n)^2$ one can take $\eta=1/\sqrt{\log n}$.

If instead $\eta$ is a sufficiently small fixed constant, (4) holds up to a sufficiently small constant times $n/\log n$. The large triples still carry a positive linear number of independent coefficients and, on a subspace of dimension at least $2k-O(\eta n)$, the coefficient words have distance $\Omega(n/(t\log n))$.

These statements are necessary conditions on the actual gate circuit. A gate bearing only mixed triples is insufficient to provide the large-triple rank in (5). The estimates allow a linear number of gates bearing large triples and do not exclude such encoders.

## 6. Finite examples including failures without the cycle condition

Run [the graph test](check_branching.py) alongside [the threshold verifier](check_thresholds.py), using Python 3.10 or newer with assertions enabled. For example use `python3 -B -Werror check_branching.py`. The [saved output](branching_checks.txt) uses Python 3.12.3. It checks (2) and (3) for all nine integer thresholds $1\le t<r/3$ on generalized Shor codes with $r=11,21$. It uses the separate formal $Y$ coordinates throughout.

In these examples the test examines all fundamental cycles directly, without deleting edges. In six cases every cycle gives zero logical label. The test verifies (5) on the complete two-dimensional logical space there, and omitting one active large triple creates an incidence defect. The other three cases illustrate why a condition on the cycles is needed. For $r=11,t=3$ and $r=21,t\in\{5,6\}$ there are no large triples, and some fundamental cycles carry nonzero logical labels. The inequality (4) cannot hold on those cycles. This illustrates the limitation of inferring (5) from just the mixed-relation identities.

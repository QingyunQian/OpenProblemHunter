# Reading the edge table from the QAOA energy

We give two results for the shared-angle circuit in [PC-4246](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4246).

* For a uniform random $n$-vertex graph, with probability $1-O(n^{-2})$ **every** nonisomorphic $n$-vertex competitor is distinguished at depth $O(\log n)$. There is a common, graph-independent polynomial-size list of angles, with inverse polynomial separation. The conclusion holds also conditional on connectivity. No access to individual gates or vertices is used.
* For **every** connected pair, equality at all depths is equivalent to unitary equivalence of two pointed cyclic representations. In particular it forces equal order, even if the orders were not specified.

The first test can fail on regular graphs. The implication from cyclic equivalence to graph isomorphism in general remains open here. [Mao et al.](https://arxiv.org/abs/2512.24577) study parity splitting and generic Lie algebra controllability. We need short, synchronized words on a graph and its unknown competitor, and an inversion using the specified scalar observable.

## 1. Producing binary vertex labels with shared pulses

Write $B=\sum_i X_i$, $C=mI/2+\sum_{ij\in E} Z_iZ_j/2$, $m=|E|$. Write $B(b),C(c)$ for the corresponding exponentials with exponent $-ibB,-icC$. Work modulo global phases in pulse identities. Any word can be written as standard layers by inserting zero angles. Inverses use angles modulo $2\pi$.

Over $\mathbb F_2$ let $d$ be the vector of degree parities and $L=\mathrm{diag}(d)+A$ the mod-two Laplacian. Define
\[
 P_0=0,\quad P_1(z)=z,\quad P_{j+1}(z)=zP_j(z)+P_{j-1}(z).
\]
Use the $t$-bit vertex labels given by the rows of
\[
 [d,\ P_1(L)d,\ldots,P_{t-1}(L)d].
\]
Call these rows $l_i$. All $P_j$ for $j\ge1$ are monic of degree $j$. For a mask $u$ write $z(u)_i=u\cdot l_i$, $\chi_u(i)=(-1)^{z(u)_i}$.

The Pauli $Z^{z(u)}$ is available as a word of length at most $10t$ in global pulses. Indeed $C(\pi)=Z^d$ up to phase. For $F=B(\pi/4)C(\pi/2)$ its action by conjugation on binary Pauli columns $(x,z)$ is
\[
 T=\begin{pmatrix}I+L&I\\L&I\end{pmatrix},
 \qquad T+T^{-1}=\mathrm{diag}(L,L).
\]
Each cost edge adds $x_i+x_j$ to the two endpoint $Z$ bits, and the mixer adds $z$ to $x$. The recursion gives $T^j+T^{-j}=P_j(T+T^{-1})$. For bit $j\ge1$ use the two conjugates of $C(\pi)$ by $F^{\pm j}$, with the plain pulse for bit zero. Multiply the chosen conjugates in increasing order of powers from $1-t$ to $t-1$. The powers telescope, costing at most $4(t-1)$ uses of $F$ or its inverse and $2t-1$ plain pulses. This word depends only on $u,t$.

Thus we can also apply $X^{z(u)}$ by
$B(\pi/4)Z^{z(u)}B(-\pi/4)Z^{z(u)}$.
Conjugating the cost pulse by this Pauli signs each edge by $\chi_u(i)\chi_u(j)$. Conjugating a mixer pulse by $Z^{z(v)}$ signs each local mixer angle by $\chi_v(i)$. A signed cost and signed mixer together take at most $60t+8$ pulses, hence at most that many standard layers.

## 2. Edge reconstruction by the energy

Use the signed cost at angle $\theta$ followed by local mixer angles $\beta_i=(\pi/8)\chi_v(i)$ as just synthesized. At zero the derivative of the correlation of distinct sites is
\[
 \partial_\theta\langle Z_i Z_j\rangle\big|_0
 = A_{ij}\chi_u(i)\chi_u(j)\sin(2\beta_i+2\beta_j).
 \tag{1}
\]
Indeed the mixer rotates $Z_i$ to $Z_i\cos(2\beta_i)+Y_i\sin(2\beta_i)$ in the observable. Only the two mixed terms and the cost edge $ij$ can give a nonzero commutator expectation on $|+\rangle^{\otimes n}$, by $i[Z,Y]=2X$. The sine here is $(\chi_v(i)+\chi_v(j))/2$. Therefore
\[
 4 E'_{u,v}(0)=\sum_{i,j} A_{ij}\chi_{u+v}(i)\chi_u(j). \tag{2}
\]
As $(u+v,u)$ runs over all mask pairs this is the Walsh transform of the **ordered** edge counts between labels. Character orthogonality recovers every count. Every graph uses the same words, even if its labels are very different.

If labels are distinct and there are no isolated vertices, all $n$ labels occur in the recovered table. Any $n$-vertex graph with the same table must have one vertex of each label. The table now gives an isomorphism. When counts differ some derivative differs by at least $1/4$. For $M=\binom n2\ge1$ the energy as a function of the single inserted cost angle has integer frequencies of absolute value at most $M$, since cost eigenvalues are integers from zero to $m$. Its values at $2M+1$ equally spaced angles recover the coefficients by discrete Fourier inversion. A derivative difference of $1/4$ forces a sampled energy difference at least $1/(4M(M+1))$ by summing the absolute frequencies. There are at most $4^t(2M+1)$ words. The argument concerns the experiment list size, not classical simulation cost.

## 3. The probability of a label collision

For $G(n,1/2)$ the matrix $L$ is uniform on symmetric binary matrices killing $\mathbf1$, by its independent off-diagonal entries. Its diagonal $d$ is uniform in the even subspace since edge incidence vectors span it. Conditioned on $d$, the remaining freedom is a uniform alternating bilinear form killing $\mathbf1$ (zero diagonal in characteristic two).

Expose $w_0=d,w_1=Ld,\ldots,w_{t-1}=L^{t-1}d$. Their row collisions are identical to those for the labels by triangularity. Fix $v=e_i+e_j$ and $n\ge3$. Before $w_h$ let $S_h=\mathrm{span}(\mathbf1,w_0,\ldots,w_{h-1})$. As long as the displayed vectors have been independent, the conditional distribution of $w_h$ is uniform on a translate of $S_h^\perp$. For $h=0$ this follows from the diagonal law. For $h\ge1$, the past fixes $L$ on $S_{h-1}$ as well as its diagonal. The remaining alternating form on the quotient by $S_{h-1}$, evaluated on the nonzero class of $w_{h-1}$, gives a uniform functional vanishing on that class. This follows by extending the class to a basis and choosing its row freely off the diagonal. The conditioning is on actual past vectors, so the constraints on the matrix are linear.

Stop if $w_h\in\mathrm{span}(S_h,v)$. Up to the first stop $v\notin S_h$, so $v\cdot w_h$ is fair. The conditional stop probability is at most $2^{2h+3-n}$ by cardinalities. Hence for a fixed pair the probability of collision is at most $2^{-t}+\sum_{h<t}2^{2h+3-n}$. Union over pairs and take $t=\lceil4\log_2 n\rceil$. The isolated-vertex probability is at most $n2^{1-n}$. Conditioning on connectivity preserves the rate since disconnectedness has probability at most $\sum_{1\le k\le n/2}\binom nk 2^{-k(n-k)}=o(1)$.

## 4. Exact characterization at all depths

Let $\xi=|+\rangle^{\otimes n}$ and $\mathcal K$ be the span of all $B,C$ words applied to $\xi$. We show that all energy functions agree exactly when there is a unitary between the two $\mathcal K$ spaces intertwining $B,C$ and taking one $\xi$ to the other.

Equality for all words of pulses implies equality of the expectations at $\xi$ of $C$ and all iterated commutators ending in $C$, by differentiation at zero. These span the Lie ideal generated by $C$ in the complex Lie algebra of $B,C$, by Jacobi. We do not yet need equality of $n$.

For any finite list of Lie polynomials from this ideal one can split each into eigencomponents of $\mathrm{ad}_B$ by polynomial interpolation on the union of the two finite frequency sets. The components remain in the ideal and have the same expectation on both sides. The expectation of **any product** of such components agrees too. To see this, sort by frequency, negative on the left, zero in the middle and positive on the right. Each interchange costs a commutator, a shorter product handled by induction. In a sorted word the rightmost positive frequency kills $\xi$ since $B$ has top eigenvalue $n$ there. Likewise a leftmost negative frequency kills the bra. Zero-frequency operators act by their known scalar expectations on the simple top eigenspace.

In particular all moments of $C$ agree. They determine the finitely supported cost law in the uniform initial state. A connected graph has exactly two maximizing strings, so its mass at the largest cost is $2^{1-n}$, determining $n$ also for a single vertex. Now the expectation of $B$ agrees. The same sorting proof gives all word moments including $B$. All Gram matrices of word vectors therefore agree, inducing the required isometric intertwiner onto the other cyclic space. Conversely such an intertwiner preserves every energy. This gives a finite linear-algebra test by generating the two cyclic spaces and comparing the word-vector maps. It does not by itself rule out nonisomorphic pairs on which the maps agree.

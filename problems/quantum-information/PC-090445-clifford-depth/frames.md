# When a third Pauli direction is necessary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The model is that of [the depth proof](depth.md). Let $r$ solve $r^3=r^2+r+1$ with $r>1$ and $\phi=(1+\sqrt5)/2$. We first give a stronger bound for encoders such as the Hadamard and controlled-NOT constructions, then a quantitative requirement on unrestricted Clifford circuits near the general lower bound. Both estimates concern the actual two-qubit depth $D$ in a chosen parallel schedule. A single-qubit change of coordinates is free.

## 1. Following a wire through swaps and local basis changes

At a two-qubit Clifford, follow each input wire to the output wire on which the projection of its Pauli plane has rank two. These two output wires are distinct by [Section 1 of the depth proof](depth.md). Transport the names of the three symbols along this bijection using the rank-two projection, including any local Cliffords along the way. This gives $n$ trajectories of wires with fixed symbol names on each trajectory, even when a gate contains a swap.

A gate is either a permutation in these coordinates or has, on each of the two wires, a unique symbol which produces no additional factor on the opposite output. Call this the distinguished symbol. If the two symbols distinguished at a gate are $a$ and $b$, each of the two other symbols of the first input produces the additional symbol $b$ on the second output, and conversely. In binary coordinates the gate is therefore an involution, since the new contributions proportional to $a,b$ never contribute back. This description works in reverse with the very same distinguished symbols. The wire identities and names are always transported before comparing symbols at different gates.

A frame on a trajectory consists of two distinct symbols used as a binary basis. Require it to contain the distinguished symbol at each branching gate, and allow a frame change between layers, at a cost of one per trajectory changed. Let $s$ be the minimum total number of changes. Initial and final frames are free. Thus $s=0$ if each trajectory uses at most two different distinguished symbols. This holds for any circuit of Hadamards, Pauli gates, swaps, controlled-NOTs and controlled-$Z$ gates, since all preserve the pair of names $X,Z$ under the rank-two projections, and each distinguished symbol belongs to this pair.

**Bound for a fixed frame.** If $s=0$ then
$$
              D\ \ge\ \log_\phi(d\sqrt{k/n}).
 \tag{1}
$$
In particular the leading coefficient of $\log_2 n$ for constant rate and linear distance is at least $1/\log_2\phi$, about $1.4404$.

Indeed the matrix of each branching gate in the selected frames consists, up to permutations, of two disjoint binary shears, one sending a bit of the first input to the distinguished bit of the second, and one in the opposite direction. The nonnegative real lift of each shear has operator norm $\phi$, since the squared singular values of $\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$ are $(3\pm\sqrt5)/2$. Use the $2k$ input symbols in the chosen frames on logical wires. Count formal paths with nonnegative integer multiplicities. Their aggregate vector initially has Euclidean norm $\sqrt{2k}$ and finally has coordinate sum at least $2kd$, since the physical weight of each resulting logical Pauli is at least $d$. Cauchy–Schwarz on $2n$ output coordinates gives (1).

**Two bounds with changes.** If a choice of frames changes at just $m$ distinct layer boundaries, then
$$
                  D+m\ge\log_\phi(d\sqrt{k/n}).
 \tag{2}
$$
At any such boundary, the change between two different frames fixes their common symbol and sends the other symbol to the sum of the two new ones. Its lifted norm is again $\phi$, even with many simultaneous changes. This proves (2). Also, for $B=\phi^D\sqrt{n/k}$ and $l$ the largest nonnegative integer with $4Bl<d$, one has
$$
                 s\ge\log_2\sum_{i=0}^l {k\choose i}.
 \tag{3}
$$
Here and below binomial coefficients vanish for indices above the row size. To see (3), use an optimal schedule and order the two bases at each change to agree on the shared symbol. Replace each change by a permutation with rank-one difference from the true binary change. The matrix of logical columns of the modified circuit differs from the original by rank at most $s$, by telescoping the product. Its total column weight is at most $2kB$ by the proof of (1). Choose $k$ columns each of weight at most $2B$. Any dependence among at most $2l$ corresponding difference columns would give the same output in both circuits for a nonzero logical input. That output would have weight at most $4Bl<d$, which is impossible. Distinct sums of at most $l$ difference columns prove (3). In particular if $k,d=\Theta(n)$ and $D\le(1-\epsilon)\log_\phi n$ for fixed $0<\epsilon<1$, then $s=\Omega(n^\epsilon\log n)$.

## 2. A quantitative condition for arbitrary Clifford encoders

Partition the $D$ layers into disjoint consecutive triples starting at layer 1, with up to two layers left over. Let $T$ count pairs of a trajectory and a complete triple in which that trajectory has **three branching gates with three different distinguished symbols**. In any such triple at least one frame change is necessary inside the triple along that trajectory. No change is charged twice, so $T\le s$. Also $3T\le2G$ for $G$ two-qubit gates.

Let $\alpha>0$ be the exponent of [the higher-power estimate](saturation.md) and $L=\lfloor\log_3(d/3)\rfloor$. There is an absolute constant $C$ such that for $d\ge9$,
$$
    6kdL\ \le\
    9r^D\left[C\sqrt{kn}+
        (6T)^\alpha(2D\sqrt{kn})^{1-\alpha}\right].
 \tag{4}
$$
Consequently, for $k,d=\Theta(n)$,
$$
\begin{aligned}
 D\le\log_r n+O(1) &\quad\Longrightarrow\quad T=\Omega(n\log n),\\
 T=O(n) &\quad\Longrightarrow\quad
 D\ge\log_r n+\alpha\log_r\log n-O(1).
\end{aligned}
 \tag{5}
$$
In the first implication a positive fraction of all trajectory triples must use all three symbols. In the second implication even a superlinear gate count is allowed. To obtain (5) use $L=\Theta(\log n)$ in (4). For the second implication we may assume $D\le2\log_r n$, as larger depth suffices directly.

## 3. Local losses in the quadratic estimate

Use the forward path-count triples $q$ and the potential $V$ of [depth.md](depth.md). For an active branching step on a single trajectory denote the other two symbol counts by $x,y$, the distinguished count by $z$, and the incoming addition from the other trajectory by $b$. Define the loss
$$
            \Delta=V(x,y,z)+r^{-2}\big(b^2-(x+y)^2-V(x,y,z+b)\big).
 \tag{6}
$$
This is nonnegative by the single-wire estimate there. At an idle or permutation step use $\Delta=(1-r^{-2})V(q)$. Summing on all wires at a layer cancels the two port terms $b^2$ and $(x+y)^2$ across each branching gate. The sum is exactly the total potential before the layer minus $r^{-2}$ times that after it.

A zero-loss branching step on nonnegative counts either has $q=0,b=0$ or, up to exchanging the two nondistinguished names, has
$$
         (x,y,z)=u(r^2,r,1),\qquad b=u(r^2+r),\qquad u>0 .
 \tag{7}
$$
Indeed the proof of [the higher-power estimate](saturation.md), Section 1, gives the nonnegative quadratic term $q^TW_aq$ and the square of the difference from the maximizing addition, for any maximizing output order. Vanishing forces the receiving index to be first for a nonzero triple, the input to be on the stated ray and the scalar addition to be exactly the one in (7). In this case the distinguished symbol changes from the smallest to the largest count, since $1+r+r^2=r^3$. The other two counts keep their order. Three consecutive zero-loss steps starting at a nonzero triple thus have to be branching and use all three distinguished symbols, in order of increasing initial count.

For a complete layer triple that is **not** counted in $T$ on a given trajectory, write $q_i$ for its four boundary triples, $0\le i\le3$, and $\Delta_i$ for the loss at step $i$ starting with $i=0$. There is an absolute constant $C_0$ with
$$
  \sum_{i=0}^3 r^{-2i}V(q_i)
        \ \le\ C_0 \sum_{i=0}^2 r^{-2i}\Delta_i .
 \tag{8}
$$
For rigor, fix the three gate types and distinguished names on this trajectory, allowing each incoming addition to be an independent nonnegative scalar. The left side equal to one defines a compact set, since $V$ is positive definite and each addition is bounded by its output coordinate. On that set the right-hand sum without $C_0$ is continuous and strictly positive. Otherwise a zero initial triple would remain zero, and a nonzero one would require three distinct distinguished symbols by (7). There are only finitely many such type and name sequences. Homogeneity gives (8). The same proof applies in reverse, because the reversed triple fails the same test.

## 4. Counting the overlaps in both directions

Use the gate incidences and anticommutation count $I$ of [the bidirectional argument](overlap.md). For an incidence at boundary $j$ its two normalized masses are
$$
       a_e=\frac{V(q_e)}{K r^{2j}},\qquad
       a'_e=\frac{V(q'_e)}{K r^{2(D-j)}} ,
       \qquad K=V(1,1,1),
$$
where $q_e,q'_e$ are the forward and backward triples. The same argument gives
$$
 6kdL\le I\le 9r^D\sum_e\sqrt{a_e a'_e}.
$$
Assign each incidence to the layer of its gate and to the trajectory carrying that end. In a trajectory triple counted by $T$ there are six incidences. Hölder's inequality from [Section 2 of the bidirectional argument](overlap.md) bounds the sum over these incidences by $(6T)^\alpha(2D\sqrt{kn})^{1-\alpha}$.

For the remaining complete triples, apply (8), with its normalization shifted to the first boundary of each triple in the relevant propagation direction. Each boundary within a triple carries at most two incidences of that trajectory. By the layer cancellation following (6), the normalized losses over the entire circuit telescope to at most $k$ forward and $n$ backward. Nonnegativity allows restriction to any subset of steps. The at most two leftover layers cost at most $4k$ and $4n$ respectively in normalized masses, since each boundary has total mass at most its initial value. Thus the remaining incidences satisfy
$$
       \sum a_e\le (2C_0+4)k,\qquad
       \sum a'_e\le(2C_0+4)n.
$$
Cauchy–Schwarz proves (4) with $C=2C_0+4$. In particular the necessity of the three distinct directions uses both the forward and inverse Clifford actions. The argument does not assume that a parity path is directed in circuit time.

**Explicit exponent.** On the $6T$ distinguished incidences alone, use the fourth-power estimate in [Section 3 of the quartic proof](power.md) in place of the earlier higher-power bound. The remaining incidences still use both quadratic estimates as above. This gives
$$
  6kdL\le r^D\left[9C\sqrt{kn}
               + C_4^2(6T)^{1/2}(2D\sqrt{kn})^{1/2}\right],
$$
where $C_4$ is the conversion constant in that proof. In particular $\alpha=1/2$ is valid in (5). The argument needs no equality characterization for the quartic polynomial.

## 5. A limitation on improving the exponent by one-wire moments

Suppose the sum of a nonnegative, continuous, positive definite homogeneous one-wire potential of degree $p$ on formal counts grows by at most $r^p$ per layer, even just up to a uniform prefactor over the whole circuit. Then
$$
                         (2/r)^p\le2.
$$
Start with $2^t$ trajectories each carrying $(1,1,1)$. Pair them, designating one wire per pair to keep for the next round. At the kept wire choose its largest symbol as the receiving one. At its partner choose a different distinguished symbol so the largest count contributes to the receiving addition. Each kept wire now has maximum at least twice the previous common lower bound. Repeat the pairing for $t$ rounds, leaving discarded wires idle. One final count is at least $2^t$. Comparing its potential with the initial sum times the growth bound gives $2^{pt}=O(2^t r^{pt})$ by compactness on the unit sphere of nonnegative triples. Taking $t$th roots proves the restriction. This concerns an approach to bounding path growth, and places no upper bound on the strength of other depth methods.

## 6. Exact checks and a negative control

Run `python3 -B -Werror check_frames.py` as in [the log](log.md). The [test](check_frames.py) verifies the transported inverse map for all 720 two-qubit symplectic maps, both shears for all 2,592 admissible frame pairs at branching gates, and all 64 three-step type sequences.

Here is a check on why (1) used a fixed frame. Label $2^{12}$ wires by binary strings of length twelve. At layer $j$, starting with $j=0$, pair strings differing only at bit $j$. Use the same distinguished symbol at both ports, cycling through $1,2,3$ across layers, with identity straight projections. This is a controlled-$Z$ up to local changes of axes. Starting at any one wire, distinct paths from one symbol arrive at distinct wires because each bit can change only in its own layer. For this circuit the actual weights of the three Paulis from one wire are [927, 1431, 1705](frames_checks.txt). Their two lightest already sum to more than $2\phi^{12}$. Translation by XOR makes this true for every input wire. Thus the aggregate support estimate with base $\phi$ cannot hold in general even after optimizing all initial pairs. This tests the proof method. Using all wires as input would give distance one, so it does not exhibit a good code.

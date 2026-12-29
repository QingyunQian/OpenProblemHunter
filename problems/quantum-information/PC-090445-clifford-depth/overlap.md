# Bidirectional propagation and a stronger logarithmic correction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This extends [the size–depth tradeoff](saturation.md) using propagation through the inverse circuit as well. Use its notation, in particular $r^3=r^2+r+1$, the same exponent $\alpha=\eta/(1+\eta)>0$, the two-qubit gate count $G$ and the two-qubit depth $D$. Let $L=\lfloor\log_3(d/3)\rfloor$. For $d\ge9$,
$$
          6kdL\ \le\ 9r^D(4G)^\alpha (2D\sqrt{kn})^{1-\alpha}.
 \tag{1}
$$
Consequently, for $k,d=\Theta(n)$ and $G=O(n)$,
$$
          D\ \ge\ \log_r n+\alpha\log_r\log n-O(1).
 \tag{2}
$$
The coefficient of the second term is twice the one obtained in [the one-direction argument](saturation.md), for the same admissible $\alpha$. We do not optimize $\alpha$ here. The general existence problem still allows a larger leading constant.

## 1. An undirected path required by anticommutation

The circuit graph has one degree-four vertex per two-qubit gate and one degree-one contact per input and output. A wire segment between consecutive vertices or contacts is an edge. One-qubit Cliffords on these segments need no separate vertices. We count both ends of every edge incident to gates when both ends are gates. There are $4G$ gate incidences.

Choose a single-qubit logical input Pauli $x$ and an output single-qubit Pauli $y$ anticommuting with the encoded $x$. Propagate $x$ forward through the circuit, and $y$ backward through the inverse circuit. At each wire segment take the binary symplectic product of the two resulting **actual** one-qubit Pauli factors. This value $h$ is constant along a segment even across local Cliffords, since the same local symplectic change takes both factors from one end to the other.

At every two-qubit gate the sum of $h$ on the four incident segments is zero modulo two by symplectic invariance. Exactly two boundary contacts have $h=1$. These are the input site of $x$ and output site of $y$, since the full symplectic product is one and the respective boundary Paulis are supported on those individual sites. It follows that the segments with $h=1$ contain an undirected path joining these contacts. Otherwise one connected component would have an odd number of vertices of odd degree. The path may reverse its direction in circuit time. We only need its length in the gate graph.

From any fixed input the number of output contacts reachable through at most $L$ gates is bounded by
$$
               1+3+\cdots+3^L=(3^{L+1}-1)/2\le d/2.
$$
Indeed a simple path has at most three choices on leaving a gate, and a path using zero gates has no branch. Each of the $3k$ choices of $x$ has weight at least $d$ after encoding, hence has at least $2d$ choices of $y$ that anticommute with it. At most two such choices are at any one contact. Thus at least $d$ choices require a path through more than $L$ gates. Each such path has at least $2L$ incident ends with $h=1$, counting the two ends of its traversal of each gate. If $I$ counts the sum over all pairs $(x,y)$ of their number of gate incidences with $h=1$, we obtain
$$
                                I\ge 6kdL.
 \tag{3}
$$
We may include commuting pairs in this count, since each extra contribution is nonnegative.

## 2. Upper bound on the overlap count

At a gate incidence $e$ let $j$ be the layer boundary at this end of the gate. For a gate in layer $t$ this is $j=t-1$ at either input end and $j=t$ at either output end. Let $f_e$ count how many of the $3k$ forward Paulis are nonidentity there, and $b_e$ how many of the $3n$ backward Paulis are nonidentity there. Then $I\le\sum_e f_e b_e$.

Use the formal paths of [the quadratic proof](depth.md) separately in the two directions. In the forward direction start with all three symbols on each of the $k$ logical wires. In the backward direction start with all three symbols on each of the $n$ output wires. Denote the resulting count triples at $e$ by $q_e$ and $q'_e$. Put $K=V(1,1,1)$ and
$$
       a_e=\frac{V(q_e)}{K r^{2j}},\qquad
       a'_e=\frac{V(q'_e)}{K r^{2(D-j)}}.
$$
The formal paths bound the actual nonidentity counts, and averaging over permutations in Section 3 of [depth.md](depth.md) yields
$$
                  f_e\le 3 r^j\sqrt{a_e},\qquad
                  b_e\le 3 r^{D-j}\sqrt{a'_e}.
$$
Apply the higher-power estimate of [saturation.md](saturation.md), Section 2, to both circuits. The inverse of a disjoint layer is another disjoint Clifford layer, so the same estimate applies. The potential on any one boundary has $(1+\eta)$-power sum at most $k$ forward and $n$ backward. Summing over input and output incidences for each layer gives
$$
            \sum_e a_e^{1+\eta}\le 2Dk,\qquad
            \sum_e (a'_e)^{1+\eta}\le 2Dn .
$$
This counts only wires touching gates and allows a boundary to be counted on both adjacent layers. Hölder's inequality with exponents $2(1+\eta),2(1+\eta),1/\alpha$ now gives
$$
          I\le 9 r^D\sum_e\sqrt{a_e a'_e}
           \le 9r^D(2Dk)^{1/(2+2\eta)}
                     (2Dn)^{1/(2+2\eta)}(4G)^\alpha .
$$
Together with (3) this is (1).

For $k,d=\Theta(n)$ and $G=O(n)$, $L=\Theta(\log n)$. If $D>2\log_r n$ then (2) already holds for large $n$. Otherwise (1) gives $n\log n=O(r^D (\log n)^{1-\alpha})$, proving (2).

## 3. Limits of the argument

A gate can be counted for many pairs in (3). The upper bound allows up to $f_e b_e$ pair contributions at one incidence. The path argument imposes a parity constraint even in the presence of cancellations. It gives no edge-disjointness between different pairs. A bound that charged one separate gate to every interacting pair would need an additional argument.

## 4. Verification and a direction-reversal example

For a finite illustration run `python3 -B -Werror check_overlap.py` with Python 3.10 or newer alongside [the threshold routines](check_thresholds.py). This check is included in the [combined verification](log.md). The [script](check_overlap.py) and [recorded output](overlap_checks.txt) were added on 2026-12-29. The CPU run concluded at 08:41:12 UTC. The test verifies parity conservation and connectivity for all 86 anticommuting input/output pairs of the $r_{\rm Shor}=11$ example from [thresholds.md](thresholds.md). It counts 1,624 gate incidences on these pairs, versus the bound of 66 in (3).

The negative control uses three wires and four controlled-NOT gates with control/target pairs $(0,1),(1,2),(0,1),(1,2)$ in that order. Take $X$ on input 0 and $Z$ on output 2. In chronological order, including the two boundary slices, the sets of wires with $h=1$ are
$$
            \{0\},\quad \{0\},\quad \{0,1,2\},
                  \quad \{2\},\quad \{2\}.
$$
The second gate creates two occupied branches from zero, while the third ends both branches on its input side. The two contacts are joined by an undirected path of occupied segments but there is no such directed path. The test checks this failure explicitly. Thus using a directed path in the parity argument would need a different definition of occupancy.

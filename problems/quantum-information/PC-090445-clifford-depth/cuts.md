# Sparse cuts of arbitrary Clifford encoders

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This result connects [the correction weights](thresholds.md) with graph depth reduction directly in the Clifford circuit, without any triangular check assumption. The cuts are a device for analyzing the binary propagation of Pauli operators. No physical operation that deletes an unknown quantum state is used for encoding.

## 1. A linear identity at an arbitrary cut

Let $M$ be the $2n\times 2k$ binary matrix of encoded logical Paulis of an $[[n,k,d]]$ Clifford encoder. Ignore phases. Let $H$ denote the output syndrome matrix, $S$ the stabilizer, and $N=\ker H$ the Pauli normalizer. Identify $N/S$ with $\mathbb F_2^{2k}$ by $M$.

In the gate graph choose $m$ internal wire segments to cut. A segment goes from a gate output to the next gate input on the wire. In the cut computation record the two Pauli bits on every selected segment at its upstream end, and feed zero to its downstream end. Put $h=2m$. Let

* $P$ be the map from logical inputs to the final Pauli bits in this cut computation,
* $F$ the $h\times 2k$ map from the same inputs to the recorded cut bits,
* $W$ the $2n\times h$ map obtained by injecting each of those bits separately at its downstream end and propagating through the **uncut** suffix.

Then
$$
                       M=P+WF.
 \tag{1}
$$
Indeed, compare the uncut and cut computations at each gate. Their difference propagates linearly, with one added source at each cut equal to the recorded bit pair. Summing the effects through the original gates proves (1), including when there are paths through several cuts.

**Theorem.** For every matrix $R$ with $HR=HW$ the columns of $P+RF$ are normalizers and
$$
 \operatorname{rank}\big([P+RF]_{N/S}\big)\ge 2k-h.
 \tag{2}
$$
For $h<2k$ let $s$ bound the physical weights of the columns of $P$, and let $t$ bound the binary row weights of $F$. If $s<d$ then
$$
          t\sum_{e=1}^h \delta(W_e)\ \ge\ (2k-h)(d-s),\qquad
          \delta(p)=\min_{Hz=Hp}|z|.
 \tag{3}
$$
Here $W_e$ is an individual propagated $X$ or $Z$ on a cut wire.

**Proof.** By (1) we have $P+RF=M+(W+R)F$. Each column of $W+R$ is in $N$. Its contribution after taking the quotient and multiplying by $F$ has rank at most $h$. This proves (2). For each $e$ take $R_e$ a minimum correction of $W_e$. At least $2k-h$ columns of $P+RF$ are nontrivial logicals. On each of their indices $i$, $|(RF)_i|\ge d-s$. The sum of these weights is at most $\sum_e |R_e|\,|F_{e,*}|$ by the triangle inequality. This proves (3). $\square$

More generally, (2) implies an obstruction to any fixed **linear** syndrome correction procedure on the short columns of $P$. Take a linear right inverse $T$ of the syndrome map on $\operatorname{im}(HW)$ and use $R=THW$. Since $HP=HWF$,
$$
             |T(HP_i)|\ge d-s
       \quad\text{for at least }2k-h\text{ input columns }i .
 \tag{4}
$$
Every one of these syndromes separately admits a correction of weight at most $s$, namely $P_i$. A map defined only on $\operatorname{im}(HP)$ can be extended to the larger syndrome space by completing a basis and choosing preimages for the added basis elements. Thus (4) also holds for a linear right inverse defined just on $\operatorname{im}(HP)$.

## 2. A classical code forced by the cut

The columns of $P$ have rank at least $2k-h$ modulo $S$ in the full Pauli quotient, directly from (1). Choose $2k-h$ such independent columns indexed by $I$. Then the binary matrix $H P_I$ has rank at most $h$. Each nonzero word in its kernel involves at least $\lceil d/s\rceil$ indices, since its sum in $P_I$ is a nontrivial logical by the independence. In particular the kernel is a classical code of length $2k-h$, dimension at least $2k-2h$, and minimum nonzero weight at least $\lceil d/s\rceil$.

If each physical qubit is incident to at most $w$ checks, the columns of $HP_I$ have weight at most $ws$. If the checks also have weight at most $w$ and each physical output wire in the cut computation depends on at most $u$ logical input wires, its rows have weight at most $2wu$. These bounds survive selecting independent check rows. Finally for $a=\lfloor(\lceil d/s\rceil-1)/2\rfloor$ the counting bound
$$
             h\ge\log_2\sum_{j=0}^{a}\binom{2k-h}{j}
$$
follows from distinctness of sums of at most $a$ syndrome columns.

## 3. Consequences for the problem

On the surviving graph let $l$ be the largest number of gates on a path. Then $s,u\le 2^l$ and $t\le2^{l+1}$. The first two inequalities follow from forward and backward branching by at most two at a gate. For the last one a recorded pair depends on at most $2^l$ logical wires, each with two bits. These estimates do not require a cut graph to be an invertible circuit.

For a hypothetical linear-size, logarithmic-depth solution, fix $0<\epsilon<1$. There are $O(n)$ internal wire segments. If necessary apply the binary-label deletion of [Section 4 of the circuit proof](quotient.md) to the gate graph, with one unit of cost per segment. The number of gate layers bounds the original path length in gates by $O(\log n)$. If it exceeds $\epsilon\log_2 n$, erasing a sufficiently large fixed number of the cheapest bit positions gives $l\le\epsilon\log_2 n$ at a cost of $O_\epsilon(n/\log\log n)$ segments. Here one may label each gate by the largest number of preceding edges on a path ending there, so the number of surviving labels bounds the number of gates on a path. The case of smaller initial depth is already impossible for linear distance at large $n$.

For **every** cut with these bounds the following are necessary.

1. Its full suffixes satisfy $\sum_e\delta(W_e)=\Omega(n^{2-\epsilon})$. In particular the mean over its cut Pauli coordinates is $\Omega(n^{1-\epsilon}\log\log n)$.
2. Every linear right inverse on the reachable short syndromes must use weight at least $d-n^\epsilon$ on at least $2k-O_\epsilon(n/\log\log n)$ input columns, which need not all have distinct syndromes outside an independent set.
3. In the LDPC case the classical code in Section 2 has length $2k-o(n)$, redundancy $O_\epsilon(n/\log\log n)$, distance $\Omega(n^{1-\epsilon})$ and a check matrix with row and column weights $O(n^\epsilon)$.

This gives a direct limitation on applying the [CSS deletion proof](deletion.md) to a general encoder. A small graph cut need not have a low-cost linear correction in the original output coordinates. The bounds here still allow large suffix correction weights, and hence they do not exclude all linear-size, logarithmic-depth Clifford encoders.

## 4. Finite checks

The [wire-cut test](check_cuts.py) uses even $k$ and the $[[k+2,k,2]]$ CSS code with all-site $X$ and $Z$ checks. Start the two extra block qubits $a,b$ in zero and plus, use each data qubit as control into $a$, then use $b$ as control into each data qubit, and finish with $b$ controlling $a$. The two input ancilla stabilizers become the stated checks. Each single data $X$ or $Z$ gains one extra occupied qubit and is a nontrivial logical, and every single-site Pauli has nonzero syndrome. Cut the two ancilla wires immediately before the last gate. The data contributions in $P$ then have weight one.

The test checks (1), (2), (3), the syndrome rank, and the correction formula of (4) for every section placing an $X$ correction at one chosen site and a $Z$ correction at one chosen site. An omitted active correction leaves nonzero syndrome. Run `python3 -B -Werror check_cuts.py` alongside [the threshold test](check_thresholds.py). The [saved output](cuts_checks.txt) covers $k=4,8,16$. This family illustrates the finite statements and has distance two.

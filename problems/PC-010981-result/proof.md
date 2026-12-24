# The normalized-summand test does not rule out a control

**Scope of this revision.** The literal linear criterion of Definition 1 in Costa and the intended absence of an order tag are inequivalent once ordered processes may have memory. I give a counterexample to that implication. The original claim of a full solution is withdrawn. Whether the stronger, physically control-free version is possible remains open here.

## A shared first slot and two optional swaps

Use three qubit slots $`C,A,B`. The past consists of qubits $`c,a,b`, and the future of $`f_c,f_a,f_b`. Start with the parallel wiring $`U_0` sending past registers in order to the three slot inputs and the three slot outputs to their respective future registers. All swaps below act on the **domain** before $`U_0`.

Write $`Q_j` for the projector on $`C^O=j`, $`S` for the swap of $`A^O` with $`b`, and $`T` for the swap of $`B^O` with $`a`. Use identities on omitted wires. Define

```math
U_1=U_0(Q_0 S+Q_1 I),\qquad U_2=U_0(Q_0 I+Q_1 T),\qquad U=(U_1+iU_2)/\sqrt2.
```

All three matrices are unitary. In the two sectors the last factor of $`U` is respectively $`(S+iI)/\sqrt2` or $`(I+iT)/\sqrt2`, unitary by Hermitian involutivity. Vectorization is linear in the chosen convention.

## Process normalization including coherent inputs

First use $`c` for $`C^I`, then send $`C^O` to $`f_c` as an unchanged control. Because this register is traced at the future, the process test is a sum over its two diagonal blocks. Even with a past entangled across $`c,a,b`, the blocks after the selected CPTP map at $`C` are subnormalized states of $`a,b` with total trace one.

In block zero use $`a` for $`A^I`, and after $`A` apply the indicated gate on $`A^O,b` with outputs $`f_a,B^I`. Finally send $`B^O` to $`f_b`. The three choices of gate for the three processes are $`S,I,(S+iI)/\sqrt2`. In block one use $`b` for $`B^I`, then the indicated gate on $`B^O,a` with outputs $`f_b,A^I`, then $`A^O` to $`f_a`. The choices are $`I,T,(I+iT)/\sqrt2`. Each circuit preserves the incoming block trace for every choice of local CPTP maps. This proves the process test without treating amplitudes within either block as a mixture. The argument also works with ancillary systems.

## The two orders

In $`U_1` the only nonparallel routing after $`C` goes from $`A` to $`B`, giving order $`CAB` in both blocks. Preparing zero at $`C^O` lets $`A` send a perfect bit to $`B`. In $`U_2` the order is $`CBA`, and preparing one lets $`B` send a perfect bit to $`A`. Thus neither branch admits the other's order.

## What the flag actually records

There is perfect correlation of **available signalling direction** with $`f_c`. In sector zero the combined gate is a partial swap from $`A` toward $`B`, and in sector one the gate is a partial swap from $`B` toward $`A`. To see a nonzero signal, initialize the other gate input at zero and compare sending zero with sending one. The later lab's probability of one changes from zero to $`1/2`. In the opposite direction the circuit has zero signal. The register $`f_c` is precisely the output of $`C` forwarded coherently. Thus this example **does** have a control of order. Both summands act throughout the domain and are normalized, with $`\operatorname{Tr}(U_1^\dagger U_2)/64=1/2`. Their nonorthogonality means that the label of the summand is not a perfect record. It does nothing to erase the order record.

## The two-slot diagnostic

Plug the identity into $`C`, identifying the domain control with the past qubit $`c`. With $`D_0,D_1` the partial swaps above as ordered two-slot circuits, the combined process is now

```math
\sum_{j=0}^1 |j\rangle_{f_c}\langle j|_c\otimes D_j .
```

This is exactly the controlled-order form exemplified by Costa's Eq. (7), with memory inside the orders. The two *summands* after the same insertion are block diagonal with pairs of blocks $`(S,I)` and $`(I,T)` in the parallel-wire identification. Each is a valid full-domain unitary process. One has order $`AB` throughout with strict signalling possible in the first block, the other order $`BA` throughout with strict signalling possible in the second. The process test follows by tracing $`f_c` as before. Thus even the two-slot case passes the literal algebraic clauses. The direct-sum structure is exhibited explicitly and is entirely consistent with this fact. It precludes the interpretation as order without control, not the displayed linear identity. The identity insertion, as in the reduction of Theorem 3, makes the issue visible.

More generally replace the coefficients by $`\cos\theta,i\sin\theta` for $`0<\theta<\pi/2`. In each block the relative gate is a Hermitian involution, so the cross terms in the unitary test cancel. The two forward signal probabilities in the example become $`\cos^2\theta` and $`\sin^2\theta` respectively. Any larger equal target dimensions admit the same construction by swaps, and parallel identity wires can pad the example. The memory hypothesis is essential to this construction. There is no contradiction with the Markovian no-go theorem.

To enforce the intended exclusion one must at least test the combined process for an orthogonal direct sum of opposite orders, including after plugging a common first slot. Requiring the individual summands to be deterministic excludes subnormalized summands supported on separate order blocks but leaves the above possibility.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

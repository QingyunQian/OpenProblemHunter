# A shared first slot and two optional swaps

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

The flag distinguishes **routing sectors**, never the index of the summand. Both $`U_1` and $`U_2` act on the entire domain and future and are separately normalized. Even for fixed $`C^O=0` both terms contribute coherently to the gate. In particular $`\mathrm{Tr}(U_1^\dagger U_2)/64=1/2`, so the branch vectors are not orthogonal. This meets the definition in the question. The resulting process itself has a circuit with controlled routing, and no violation of a causal inequality is claimed. The idle wires passing intermediate slots are precisely the departure from Markovian branches.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

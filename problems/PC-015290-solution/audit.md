# PC-15290 · Adversarial checks on the reduction

* With a single logical qubit the path has two edges. The two endpoint pair checks and the middle four-site check give three independent checks on four sites. The logical Pauli link intersects a pair in one position. This also covers each switch.
* An arbitrary gate straddling proof blocks is allowed. Its compression is scalar, including when the actual incoming state is slightly outside the code. The contraction argument sums the error before normalization, which avoids an exponential factor per step.
* The two switches cannot be flipped together by one compressed path gate. A physical gate touching one of their qubits each compresses to a scalar. Thus there is a disagreement of constant probability even if the physical path makes very many small moves.
* On an agreeing switch sector the history Hamiltonian is off, but the code penalty is still on. This is why small **total prefix displacement** is proved when forming the history. Reversing the actual circuit after the switches agree again cancels its error exactly.
* The coefficient of the code checks allows leakage on the pulse scale while bounding total product error over the entire length budget. The NO argument uses that product bound only at the large time-zero component. Dividing it by the history amplitude would invalidate the reduction.
* In the history propagation argument the illegal clock component is removed by an invariant projection. Coherent cancellation between legal and illegal substrings cannot defeat the bounds. The disabled sector cannot interfere since the disagreement projection commutes with all terms.
* The ideal unitary substitutions preserve all check sectors. Rounding is only after analysis of the ideal Hamiltonian, with total error smaller than the YES slack. The proof never assumes exact commutation for the rounded input.
* The output is an explicit list of local terms and two polynomial-size endpoint circuits. Exponential choices belong only to the existential path. The reduction does not synthesize either proof or their small history when producing the instance.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

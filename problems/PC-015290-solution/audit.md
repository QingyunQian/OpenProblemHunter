# PC-15290 · Adversarial checks on the reduction

* With a single logical qubit the path has two edges. The two endpoint pair checks and the middle four-site check give three independent checks on four sites. The logical Pauli link intersects a pair in one position. This also covers each switch.
* An arbitrary gate straddling proof blocks is allowed. Its compression is scalar, including when the actual incoming state is slightly outside the code. The contraction argument sums the error before normalization, which avoids an exponential factor per step.
* The two switches cannot be flipped together by one compressed path gate. A physical gate touching one of their qubits each compresses to a scalar. Thus there is a disagreement of constant probability even if the physical path makes very many small moves.
* On an agreeing switch sector the history Hamiltonian is off, but the code penalty is still on. This is why small **total prefix displacement** is proved when forming the history. Reversing the actual circuit after the switches agree again cancels its error exactly.
* The coefficient of the code checks allows leakage on the pulse scale while bounding total product error over the entire length budget. The NO argument uses that product bound only at the large time-zero component. Dividing it by the history amplitude would invalidate the reduction.
* In the history propagation argument the illegal clock component is removed by an invariant projection. Coherent cancellation between legal and illegal substrings cannot defeat the bounds. The disabled sector cannot interfere since the disagreement projection commutes with all terms.
* The ideal unitary substitutions preserve all check sectors. Rounding is only after analysis of the ideal Hamiltonian, with total error smaller than the YES slack. The proof never assumes exact commutation for the rounded input.
* The output is an explicit list of local terms and two polynomial-size endpoint circuits. Exponential choices belong only to the existential path. The reduction does not synthesize either proof or their small history when producing the instance.

## Stronger two-local reduction

[The new proof](two-local.md) has its own parameters, clock and proof penalties. To reproduce [its checks](two-local.txt) run `python clock_test.py` with SymPy followed by `python exchange.py` with NumPy. The examples used SymPy 1.14.0 and NumPy 2.2.6. All operations in the tests are exact. The modular matrix products and elimination steps reduce their inputs to residues below 101 with inner dimensions at most 196, well within signed 64-bit range.

* The verifier acts on **physical** proofs after an internal decoding circuit. The check on total spin only enforces the compression argument. The verifier need not commute with the spin projections.
* The history errors made while synthesizing the small tail occur on an idle list. Its excitation number is exact. The verification energy on the active list is bounded at every individual transfer, including the first and last label of a sweep.
* The five-bit cut flux comes from the middle weights on both sides of the matrix element. This gives a lower bound on active probability of order $`1/m`$. The conditional norm loss is only of order $`\sqrt m`$.
* The verification part is a sum of positive squares before expansion. A hopping summand of an expanded square can have either sign. Its support consists of just two clock bits. Collecting each pair with its transpose gives a real symmetric local term. Rounding is applied to the input after the estimates on the ideal sum.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

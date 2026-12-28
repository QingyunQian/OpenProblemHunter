# PC-15290 · NEXP-completeness for explicitly local Hamiltonians and unrestricted two-qubit paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015290/) · **full solution**

The stated exponential-length, inverse-exponential-gap problem is NEXP-complete under polynomial-time many-one reductions, even for real rational Hamiltonians given as sums of two-qubit terms. The path gates can be arbitrary complex two-qubit unitaries on any pair. The endpoints require only basis states and singlet pairs, and the final YES distance can be zero.

The stronger reduction in two-local.md uses two total-spin penalties, a single excitation shared among three clock lists and a probability estimate across a five-bit cut. The verifier splits each clock vector into product-basis components and recombines them with signs. This implements every propagation equation by terms involving at most two physical qubits.

The [earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/938ad87bf5697721337a7f87fc8003c7a8eee8b7/problems/PC-015290-solution) gave a fixed constant locality. The new two-local hardness proof uses a separate construction. For membership see Section 7 of proof.md. Both proofs allow unrestricted path gates. No bounded-degree or spatial geometry restriction is assumed. The scripts check the exchange algebra and finite clock, pulse and traversal identities.

[Two-local theorem](two-local.md) · [Clock and cut tests](clock_test.py) · [Exchange algebra](exchange.py) · [Exact outputs](two-local.txt)

[Original constant-local construction and membership](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Gharibian and Sikora, Ground state connectivity of local Hamiltonians](https://arxiv.org/abs/1409.3182).
- [Gharibian and Rudolph, Sections 4, 7 and Appendices A–B](https://arxiv.org/abs/2206.05243) for short pulses and the prior sparse separable variant.
- [Pereszlényi, Theorem 1.1 and Section 3](https://arxiv.org/abs/1205.2761) for the perfect-completeness two-proof verifier.
- [Bacon, Kempe, Lidar and Whaley](https://arxiv.org/abs/quant-ph/9909058) and [Kempe, Bacon, Lidar and Whaley, Theorem 5](https://arxiv.org/abs/quant-ph/0004064) for exchange control of singlet encodings.
- [Nagaj, Universal 2-local Hamiltonian Quantum Computing](https://arxiv.org/abs/1002.0420) for related two-local clock techniques.

Text and data CC BY 4.0. Code, where present, Apache-2.0.

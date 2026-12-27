# Sources, comparison and checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Yi-Kai Liu](https://arxiv.org/abs/0712.1388) introduced the one-sided consistency problem, proved oracle reductions and asked about StoqMA membership. [Bravyi, Bessen and Terhal](https://arxiv.org/abs/quant-ph/0611021) supply the standard stoquastic local Hamiltonian characterization used in Section 4. See also [Grilo and Rozos](https://arxiv.org/abs/2605.02845) for stoquastic sparse Hamiltonians and discussion of local consistency.

[Broadbent and Grilo](https://arxiv.org/abs/1911.07782) proved Karp hardness for the ordinary QMA density-matrix consistency problem using locally simulatable histories. That result motivates the local simulation step. Here only particular diagonals and matching propagation coherences must be specified. The permutation implementation on parity wires, the parked zero pairs, and the one-sided target matrices retain a single adjustable output coherence without any StoqMA amplification assumption. The additional membership argument uses empirical diagonal penalties and saturated two-by-two blocks. General membership is left open and characterized by a common-witness list problem.

Run `python3 verify.py` with the standard library. One CPU thread returned PASS for all 64 physical inputs to the three-wire encoded circuit, four full history examples using nine gates each, and 1,022 frequency-square tests. The checks form reduced entries by tracing the complementary configurations in exact integer arithmetic, including at times away from the gate being checked. The gap and soundness estimates are analytic.

OpenAI Codex (GPT-6) assisted with literature search, derivation, drafting and checks.

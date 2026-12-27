# Sources and verification

[PC-015292](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15292) asks about all fixed localities. The result here isolates a four-local case by overlap, multiplicity, incidence and single-qubit conditions.

* [Bravyi and Vyalyi](https://arxiv.org/abs/quant-ph/0308021) develop the commuting-interaction algebra approach. The observation about commuting coefficients in a common intersection is a standard ingredient.
* [Aharonov, Kenneth and Vigdorovich](https://arxiv.org/abs/1803.02213) analyze qubit Hamiltonians on surface complexes. Our assumptions are on incidences, without an embedding. They exclude classical sites and many sparse cases handled by other methods.
* [Bostanci and Hwang](https://arxiv.org/abs/2410.10495) treat rank-one interactions on specified 2D and 3D structures. Here terms of arbitrary rank are admitted under the overlap hypotheses.
* [Shalit and Zhandry](https://arxiv.org/abs/2609.38957) provide the recent complexity context. The partial theorem implies no general separation of complexity classes.

The new argument counts axis disagreements and directed dependence relations inside a term to force a single Pauli parity. The perturbation extension uses polynomial-size invariant cosets after stabilizer elimination.

## Verification log

Ran `python3 verify.py`, standard library, one CPU core. The admissible overlap graph counts on one through four sites were 0, 0, 1 and 10 out of 1, 4, 64 and 4096 graphs. Each admissible graph passed the exact parity-orbit test. All 32 qubits, 16 stars and 24 squares in the cube example passed the incidence and commutation checks. The verification supplements the general proof.

OpenAI Codex (GPT-6) assisted with literature review, derivation, writing and verification.

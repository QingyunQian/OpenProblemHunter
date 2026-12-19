# Sharp logarithmic thermal mutual information with an arbitrary interacting half-chain

[PC-12342 · Sharp low-temperature power for mutual information across one spin-chain cut](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12342) · partial result · [Original thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/3950)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For an arbitrary bipartite spin Hamiltonian with a qubit register on one side I prove an upper bound of 24 times the sum of log(1 + beta g_j), where g_j are the singular values of the commutator component outside the linear span of the register Majoranas in a thermal inner product. This gives a sharp worst-case order Theta(log beta) for a quadratic half-chain coupled by arbitrary bounded finite-range spin terms to an unrestricted interacting half, with an open XX lower bound. Neither global Gaussianity nor parity conservation is required.

This extends the original free-chain bound through a local rotation of the canonical purification and an operator-space projection. The unrestricted two-sided interacting exponent remains open. The commutator residual can have extensive rank there, so this gives no improvement of the general 2/3 upper exponent.

[Proof, assumptions and sources](proof.md) · [CPU check](check.py) · [Output](output.txt) · [Development log](log.md) · [Original note](../proof.md)

## Reproduction

Run with Python 3.12 with assertions enabled. The reference environment used NumPy and SciPy with one BLAS thread.

    python3 check.py

Codex assisted with searches, derivation, writing and tests. Text and original data are CC BY 4.0, code Apache-2.0. Third-party measurements and calculations are attributed in the note and retain their underlying terms.

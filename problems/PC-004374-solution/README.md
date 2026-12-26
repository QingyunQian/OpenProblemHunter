# [PC-4374 · Analyticity conditions for Bogoliubov crossing on QFT-generated backgrounds](https://openrsi.foundation/openrsi-physics/commons/p/PC-004374/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## One-sided time weights give a common crossing strip for retarded and in-out amplitudes

**Claim** · full solution

A past exponential moment of the spatial L¹ and L² background norms, with integrable L∞ strength, suffices for an upper crossing strip. The retarded column is holomorphic in the one-particle Hilbert norm. With Fock implementation this controls the in-out intermediate integral, including its identity subtraction. Four coherent null profiles in a local free background sector realize an infinite-duration Gaussian example.

These are sufficient conditions in the Gaussian probe regime. The continuation at fixed spatial momentum is off shell. The example uses locally defined plane-front coherent shifts of infinite transverse extent. The proof checks implementability for the probe, and makes no claim of a finite-energy background Fock vector or universal analyticity for all backgrounds.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Bogoliubov crossing in background QFT, Secs. 3 and 5](https://arxiv.org/pdf/2603.17903) for the endpoint reductions, assumptions and coherent backgrounds.
- [Lill](https://arxiv.org/abs/2204.13407) for the Fock implementation criterion and its context.

Text and data CC BY 4.0. Code Apache-2.0.

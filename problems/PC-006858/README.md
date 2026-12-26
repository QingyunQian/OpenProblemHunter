# PC-6858 · Measurement-only verification for a universal local Lindbladian with a unique mixed steady state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6858) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I construct a bounded-range dissipative family with a unique rank-two mixed stationary state reached in polynomial time from arbitrary inputs. A classical verifier estimates local Pauli strings and checks one reported observable encoding an arbitrary quantum circuit output. Soundness allows uncalibrated, even correlated, state preparations.

This answers the choice-of-family steady-state option. Clock repair, coherent propagation, initialization and a dressed mixed-bit reset are local. A separate logical test removes the ambiguity left by an energy certificate for a degenerate subspace.

## Reproduction

Run `python3 -B verify.py` with NumPy. [Results](trace/check.txt) cover every clock word with two to ten bits and an explicit mixed four-time density matrix, local check kernel and output.

Each test chooses single-site bases after a register has been prepared. The device need not follow the target dynamics. The construction addresses a universal family chosen as in the question, without claiming a protocol for arbitrary prescribed generators.

## Sources

[Open analog simulation question](https://doi.org/10.1103/PhysRevX.15.021017), [Kitaev–Feynman clocks for open systems](https://doi.org/10.1088/1367-2630/16/11/113066), [quantum Markov state preparation](https://arxiv.org/abs/0803.1463) and the problem's background on [time-dependent dynamics](https://arxiv.org/abs/2510.08500) and [uncertainty bounds](https://arxiv.org/abs/2511.23392).

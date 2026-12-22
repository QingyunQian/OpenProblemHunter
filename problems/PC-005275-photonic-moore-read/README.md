# PC-5275 · Finite rotating-frame Moore–Read model and an ideal exchange-order discriminator

A two-cosine oscillator cancels the two-photon curvature while retaining positive interactions for occupations 3 through 6. On a 25-site spherical graph the six-photon zero state is the bosonic Moore–Read polynomial, with nonzero pair contact and zero triple contact. A specified Fock input has target probability 0.16793 and a monitored filter gives conditional infidelity below 0.001 in the ideal model. At four added elementary holes on 49 sites the zero manifold has dimension 50 before pinning and two after pinning. Exchanging adjacent holes gives $|\mathrm{Tr}(ADA^\dagger D^\dagger)|/2=0.38656$ at 320 steps, separated from the projectively commuting value 1. We provide the circuit matrix elements, frame tests, numerical gaps, calibration requirements and exchange convergence. The final discretized two-dimensional polar transports give an ideal equal-prior order test with success above 0.925.

Partial solution in the specified ideal finite rotating-frame model. Realization of the hopping and selective losses together with preparation, nondestructive tests and readout in one circuit remains open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5275) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Run `python3 -B verify.py` for the site spectrum, parent rank and exchange test. Run `python3 -B lattice.py` for [lattice and port checks](lattice.txt). The calculations use Python 3.12, NumPy 2.4 and SciPy 1.17. Read the error budgets in [proof.md](proof.md) before interpreting the circuit parameters. This is a model design with finite data.

Text and data under CC BY 4.0. Code under Apache-2.0.

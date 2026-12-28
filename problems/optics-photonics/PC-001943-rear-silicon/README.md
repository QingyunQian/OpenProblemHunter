# A seven-order lossless rear reflector with 0.85340 mean silicon absorptance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-1943](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1943) · partial result

For a 6 μm slab with 350 nm pitch, one fixed hexagonal nonlocal surface kernel gives unpolarized photon-weighted absorptance 0.85340 over 930–1000 nm versus the specified 0.73377 reference. Both polarizations exceed 95% of the reference in all seven bins.

A lossless multiport delay kernel couples seven orders. The numerical Maxwell calculation includes a coating sweep, power checks, 53 radiative poles per polarization and an eightfold resolution increase. Median linewidth/spacing rises from about 0.18 to 0.71 as absorption increases.

The target is met for a spatially dispersive ideal boundary. I have not established a local etched profile realizing it. The solar weighting and pole convention are explicit.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Requires Python 3 with NumPy. Tested with NumPy 2.4.3, single-threaded BLAS. The real-frequency grid refinement and pole extraction are numerical checks.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

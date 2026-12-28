# Higher Casimir flux in a quasi-steady scaling for rough and smooth Kraichnan fields

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-6649](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6649) · full solution

For every even power p≥4 I derive the exact two-sided filtered budget for the specified relative Casimir. In an explicit quasi-steady scaling with observation time T=ν^(−1/2) and heating time of order T², the time-averaged transfer converges uniformly across a widening band of resolutions to the same positive constant as the microscopic collisional loss for both rough and smooth fields.

The plateau follows from a two-particle decorrelation estimate using an integrated Brownian motion with a singular time change. Injection into every scale does not preclude such a plateau in the smooth case. I also show why the smooth fixed-time limit is different.

This resolves the existence questions in the stated slow-heating regime, with the flux normalization and initial-data family explicit. It does not assert universality for all orders of limits or an instantaneous plateau.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

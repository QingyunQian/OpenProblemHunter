# A positive all-coupling diffusion bound in the dipolar crystal phonon Hamiltonian

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-3360](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3360) · partial result

For the continuum impurity in the periodic crystal with the source's linear acoustic phonon coupling, the zero-temperature imaginary-time diffusion coefficient exists and is strictly positive at every positive layer separation. This gives a finite diffusion mass without assuming weak coupling or projecting to a single band.

A marked interaction expansion leaves a positive density of free winding blocks. Their conditional variance gives the lower bound, and spectral concavity gives the stationary bulk limit.

This resolves the stated harmonic-model step. The original fermion model, including effects outside the normal-process phonon Hamiltonian, and the liquid regime remain open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

# A spinor molecular R matrix for active core and continuum electrons tested on HCl

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-4002](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4002) · full solution

I give and implement a matched two-component molecular formulation using one ZORA kinetic operator and conormal flux for active core spinors, continuum channels and time propagation. The HCl calculation gives a Cl 2p spin–orbit centroid gap of 1.638 eV versus about 1.66 eV in spectroscopy.

The same interface operator enters stationary elimination and probability transport. I test three resolved strengths, mesh and matching-radius sensitivity, screening changes, and flux balance for a packet crossing the boundary.

This is a frozen-spectator active-electron benchmark. The smaller molecular-field splitting is underestimated at 49.7 versus 80–85 meV. The centroid agreement is sensitive to screening.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3 with NumPy 2.4.3 and single-threaded BLAS. Compare the refinements and flux checks as documented in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

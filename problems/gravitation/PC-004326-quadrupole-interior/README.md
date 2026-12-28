# A stratified elastic sequence with exact Zipoy–Voorhees matching

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-4326](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4326) · full solution

I construct an axisymmetric prestressed material with a specified stored energy and central-density sequence. It has a regular interior, an exact free-traction surface, and a Zipoy–Voorhees exterior with continuous fundamental forms. The quadrupole is nonzero for small nonzero deformation.

The explicit matched collar retains all angular terms. I give the area radius, uniform dominant-energy control on the shell, and limiting mass and compactness for the sequence. The construction works beyond first order.

This is inverse material design. Composition varies along the sequence. No stability or universal bound for other matter is asserted.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.

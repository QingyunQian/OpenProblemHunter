# A nonlinear free-energy comparison and a reversal between stealthy FCC and BCC

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-5434](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5434) · partial result

For any admissible Bravais crystal I obtain the coefficient 3/2 − D/4 of T log(1/T) in the restricted free energy per site, with D a reciprocal-space rank deficit. The full nonlinear interaction is retained and the thermodynamic limit taken first. At χ=0.58 FCC wins over BCC and simple cubic. Near the upper FCC endpoint BCC wins over FCC.

Integer enclosures and an endpoint comparison prove at least one reversal in the restricted weights. The proof handles an extensive number of null directions where a harmonic determinant is singular.

Each displacement is restricted to a fixed multiple of T^(1/4). The unrestricted Gibbs ensemble and global phase boundaries remain open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

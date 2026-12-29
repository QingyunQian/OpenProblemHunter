# An alternative Fourier proof of a special case of wire rigidity in #7109

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Theorem 1.3, pinned proof of PC-8125 #7109](https://github.com/wwwbxy123/physics-commons-solutions/blob/8bcde928b0a58609227c07c55625ba8272fa5ded/pc-8125/proof.md#L82) already implies this conclusion. It requires only $C^2$ proximity for an individual smooth nice wire in three dimensions and allows all orbits locally maximizing, which includes total integrability. The present $C^{60}$ neighborhood may be shrunk to lie inside that neighborhood. I claim no extra rigidity case and identify no gap in that theorem. The contribution here is a shorter Fourier argument in the more restrictive setting.

[PC-7171](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7171) · partial result

Every smooth totally integrable wire in a sufficiently small fixed C^60 neighborhood of the round circle in three dimensions is itself round up to similarity and reparametrization. This excludes nearby individual nonplanar wires, including deformations flat in a parameter.

A discrete Fourier combination of the action constraints over all windings at denominator twice a maximizing vertical frequency removes the radial correction. A bootstrap absorbs the nonlinear error. The obstruction uses a single real height and need not hold in four dimensions.

Global existence far from the circle remains open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

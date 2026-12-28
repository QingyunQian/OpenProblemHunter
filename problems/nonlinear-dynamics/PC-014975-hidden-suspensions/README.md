# Identical periodic orbit geometry for hidden and self-excited three-dimensional attractors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-14975](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14975) · full solution

A hidden attractor and a self-excited one can agree on an entire neighbourhood of the same suspended chaotic set. This preserves every embedded orbit, period, multiplier and matched section. In a mixing hyperbolic return class I derive exponential primitive-orbit growth, maximal-entropy filling and exponentially thin past cylinders.

This answers the structural separation question under the given basin definition, and gives a filling law with explicit dynamical hypotheses. The examples are smooth three-dimensional flows with bounded absorbing sets.

The growth and layer estimates use hyperbolicity and mixing. No common numerical exponent is assumed for general flows and pointwise negative divergence is not imposed.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.

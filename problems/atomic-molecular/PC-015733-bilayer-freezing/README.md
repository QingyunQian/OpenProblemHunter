# Large-separation shifts of freezing and layer locking in antidipolar bilayers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-15733](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15733) · partial result

The acoustic contribution shifts the two coexistence densities at order h⁻⁵. I give both coefficients in terms of isolated-layer data, show a mixed liquid–solid pair is disfavored at this order, and find hollow stacking in the leading static registry energy.

The transition stays first order at sufficiently large separation under the stated assumptions on the branches. The algebraic shift and the exponentially small translation dependence enter at different scales.

No extrapolation to close layers. A numerical prediction for a particular repulsive core still requires solid and liquid branch data.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

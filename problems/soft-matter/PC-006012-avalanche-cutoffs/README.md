# The apparent kernel dependence of the static avalanche cutoff slope shrinks under a matched lower-size cut

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-6012](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6012) · partial result

In a matched 2×2 study of reset fractions and elastic symbols, the full-release kernel contrast in the effective exponent goes from −0.0594 ± 0.0118 on L=8–48 to −0.0104 ± 0.0351 on L=24–48. Using signed stress release instead of absolute slip hardly changes the last fits. Reset fractions still have a large amplitude effect.

Athermal quasistatic strain control in two dimensions with fixed long-wavelength coupling, six sizes, and six independent runs per cell. I measure slope drift and contrasts by deleting runs, not individual avalanches.

The small-window contrasts are compatible with a common exponent. Neither equality of the limiting exponents nor the full cross-model extrapolation is established.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Needs Python 3, NumPy and a C++17 compiler named g++. The driver builds in a temporary directory. Use one thread for BLAS. The reported simulation is seeded. Library-dependent random transforms and floating point arithmetic can affect paths.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.

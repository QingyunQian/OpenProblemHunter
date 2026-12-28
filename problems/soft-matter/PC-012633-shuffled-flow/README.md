# Mechanical noise replay captures the shuffled flow curve but misses the thermal exponent contrast

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-12633](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12633) · full solution

I measured every site's incoming non-self increments and drove fresh single-site models with the complete tapes. At L=16 and T=0.025 the shuffled-minus-spatial fitted exponent gap was 0.09369, versus 0.01159 in replay. The discrepancy was −0.08210 ± 0.02415 (one jackknife SE). At zero temperature the exponent discrepancy is less conclusive.

Both questions for a specified matched EPM pair in overlapping flow. The noise correlations differ. Unconditional measured-noise replay fails as an explanation across both temperatures, even retaining temporal order. I include a time-permutation control, two sizes and a smaller time step.

This is an empirical answer for fitted slopes, with a periodic Fourier kernel and exponentially relaxing finite episodes. It does not assert universal asymptotic exponents or exclude conditional feedback closures.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Needs Python 3, NumPy and a C++17 compiler named g++. The driver builds in a temporary directory. Use one thread for BLAS. The reported simulation is seeded. Library-dependent random transforms and floating point arithmetic can affect paths. SciPy is also required.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.

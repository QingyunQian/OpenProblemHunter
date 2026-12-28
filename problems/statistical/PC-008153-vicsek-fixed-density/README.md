# A fixed-density surface term in disordered Vicsek wall pressure

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-8153](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8153) · partial result

At fixed mean density a negative one-wall excess Γ and increasing contact pressure imply a repulsive −2p′Γ/L term if the direct fixed-core interaction is shorter ranged. Even exponential direct interactions need not produce exponential pressure at fixed N/(WL). At full angular noise the force vanishes exactly.

I derived the ensemble correction and compared the near-wall deficit, core shifts and collision pressure across eight widths. The simulator includes an independent full-noise check.

The sign mechanism is conditional. The finite widths do not prove the infinite-wall asymptotic at noise 0.6. The predicted coefficient is sensitive to the fitting window.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Python 3 with NumPy and a C++17 compiler named g++. The script builds strip.cpp in a temporary directory and runs it on one thread.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.

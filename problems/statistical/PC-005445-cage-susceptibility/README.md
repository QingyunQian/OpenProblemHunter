# A planted-box estimator and explicit cage-selection sensitivity at reduced density 5.10

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-5445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5445) · full solution

At reduced density 5.10 I implement a planted Mari–Kurchan protocol with a common six-lag cage rule, independent-box jackknife and bootstrap. Across d=3,4,5 the upper 1% contributes 22–36% of the unfiltered second moment at the last lag. At (d,N)=(4,96) changing the cage definition moves the ratio from 2.980 to 4.805, compared with a 0.00139 selected-sample bias correction.

The requested finite-d estimation protocol, with independent planted systems, size, lag and cutoff controls. Both the conditional cage quantity and the raw ratio are reported. I reject an unconditional plateau interpretation where the lag check fails.

The selected observable is conditional on checkpoint retention. The simulations do not determine an infinite-d extrapolation or guarantee an escape-free plateau.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Needs Python 3, NumPy and a C++17 compiler named g++. The driver builds in a temporary directory. Use one thread for BLAS. The reported simulation is seeded. Library-dependent random transforms and floating point arithmetic can affect paths.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.

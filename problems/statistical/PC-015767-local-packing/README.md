# Sharp local distance-k packing threshold at every fixed exclusion radius

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-15767](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15767) · partial result

For every fixed k≥2, the sharp leading size attainable by finite-radius algorithms on G(n,d/(n−1)) is n log(d^k)/d^k as n and then d tend to infinity. This is half the unrestricted optimum. The barrier holds even for radii o(log n/log log n), vertex labels and shared randomness.

A Poisson-tree empty-ball estimate gives the matching local construction. A joint path count controls the correlations created by taking graph powers during edge resampling. The argument also gives a polynomial-degree obstruction with explicit reliability, norm and repair conditions.

The local algorithm question has matching bounds in the stated regime. Growing d and general polynomial-time algorithms remain open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

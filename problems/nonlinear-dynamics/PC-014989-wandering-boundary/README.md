# A finite-contact obstruction and uniform fast escape for a hidden wandering boundary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-14989](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14989) · partial result

If a hidden boundary point exists, every point in the compact closure escapes at a common shifted maximum-modulus rate. The function has no finite asymptotic value. A finite-contact loop cannot surround a repelling periodic point in the filled interior. In particular the whole boundary is outer if it is locally connected.

Later wandering components must avoid each earlier filled closure. Combining this with the Julia blowing-up property gives uniform escape. An index bound on iterated loops and descent of a continuous logarithm give the topological obstruction.

The general non-locally-connected case remains open. The polygon examples illustrate winding conventions. The argument is analytic.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

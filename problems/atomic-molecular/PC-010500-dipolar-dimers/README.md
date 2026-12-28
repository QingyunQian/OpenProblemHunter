# An all-particle dimer threshold in the strong-exchange dipolar lattice

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-10500](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10500) · partial result

For J⊥=Jz=J, W=0, J/4<V<3J/4 and sufficiently small t/J I prove a lower bound for every particle number at the isolated dimer threshold with a positive excess at fixed density. In contrast, a dense Néel trial state already undercuts separated pairs for the specified conventional model at J>8t.

The bound rules out preemption by larger clusters and phase separation from vacuum. The effective dimer mass and the dilute two-dimensional expansion give an extended-s pair-correlation plateau at strong exchange.

The threshold bound is microscopic. The long-distance condensate prediction uses dilute effective theory and is not a nonperturbative proof of order at finite filling.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

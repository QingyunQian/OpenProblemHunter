# A strong-loss coexistence threshold for a multimode density-wave shell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-4486](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4486) · partial result

The density-wave transition remains discontinuous at strong cavity loss in the specified projected shell theory. In the wide-shell limit I find scaled coexistence control −2.030810 and order-parameter jump 2.118242. A finite pump ceiling can instead keep the entire accessible interval disordered.

The response and noise retain the full loss-to-detuning ratio. A comparison of ordered and disordered free energies gives a finite-cutoff threshold, with explicit strong-loss examples.

The prediction assumes a thermalized low-frequency pair-channel shell and a surviving condensate. Mode-dependent temperatures and omitted resonant vertices are outside this treatment.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

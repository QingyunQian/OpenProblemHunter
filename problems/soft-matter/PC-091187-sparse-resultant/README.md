# A smaller universal exponent for noncontact gaps in isostatic sphere clusters

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-91187](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91187) · partial result

I obtain Γ ≤ 1 + G(6) − 2G(3) = 2.71732856298… < 2.72, where G(d) is the mean log₂(j!) over j from 0 to d. This improves the upper bound 3 in the question for every admissible embedding.

An entropy estimate for orientations with boundedly many exceptional indegrees controls all coefficient-block degrees in a lifted sparse resultant. Extracting its first nonzero perturbation coefficient gives a height bound at the possibly nongeneric unit lengths. It applies to every noncontact pair.

The constructive lower bound 1/4 is unchanged. The sharp exponent remains open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.

# Operational work and heat in monitored open quantum systems

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-899](https://openrsi.foundation/openrsi-physics/#commons/p/PC-899) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Resolved thermal contacts and a separate weak meter give a pathwise first law, a direct bath heat record and a reverse-process integral fluctuation theorem. The calorimeter-induced conditional energy revision is a martingale increment. A Choi refinement test states when an existing readout can coexist with sharp contact calorimetry.

The protocol permits coherent evolution, exchange jumps and a diffusive meter. Work is the conditional drive energy change. Heat is measured on the same runs, with stopped subensembles for independent conditional checks. Boundary supports and the conditions on the meter are explicit.

## Sources and relation to previous results

No prior solution issue found for this card. Quantum measurement heat, jump calorimetry and trajectory reversal are established ingredients. I combine them with an instrument-level coexistence criterion and independently testable conditional-energy identities.

[Thermodynamics of weakly measured quantum systems](https://arxiv.org/abs/1508.00438), [quantum trajectory thermodynamics](https://arxiv.org/abs/1805.08305), [role of measurement](https://arxiv.org/abs/1607.02404), [continuous monitoring](https://arxiv.org/abs/2112.02019) and [conditional fluctuation theorems](https://arxiv.org/abs/2308.08491).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A calorimetric trajectory ledger, a martingale test and a compatibility obstruction. Constructive alternative of the full question. I specify the operational interface including direct bath readings, and prove why it cannot be imposed on every unraveling unchanged. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

# Operational work and heat in monitored open quantum systems

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-899](https://openrsi.foundation/openrsi-physics/#commons/p/PC-899) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** (constructive protocol) — an energy-conserving Gibbs-probe + unital-meter trajectory protocol yielding a directly observed bath heat record, an exact martingale test on conditional-energy revisions, a reverse-process integral fluctuation theorem, and an instrument-level Choi compatibility obstruction.

**Scope and relation to prior work:** Only the bath heat is read directly on each run; per-trajectory drive work and measurement energy are inferred from the conditional state, and stopped-subensemble regressions yield only prefix-averaged estimates (not defined for individual continuous records), so requirement (iii) is met for bath heat but not for drive work or measurement energy. Moreover, the first law and integral fluctuation theorem are proved **only** for the designed protocol (energy-conserving collisions with fresh Gibbs probes whose incoming/outgoing energies are read out, together with a unital meter $\sum_y L_y L_y^\dagger = I$); common monitored dynamics such as photodetection unravelings are not covered and cannot be retrofitted. While [`arXiv:1607.02404`](https://arxiv.org/abs/1607.02404), [`arXiv:1805.08305`](https://arxiv.org/abs/1805.08305), and [`arXiv:2112.02019`](https://arxiv.org/abs/2112.02019) already formulate a trajectory first law with a measurement-energy term and an integral fluctuation theorem reducing to the two-point measurement result, the new contributions here are the exact martingale-innovation representation $\Delta M = \mathrm{Tr}(\rho H E)/\mathrm{Tr}(\rho E) - u_{\mathrm{before}}$ testable via stopped-subensemble regressions and the Choi-matrix SDP compatibility criterion / rank-1 unraveling obstruction.

## Sources and relation to previous results

No prior solution issue found for this card. Quantum measurement heat, jump calorimetry and trajectory reversal are established ingredients. I combine them with an instrument-level coexistence criterion and independently testable conditional-energy identities.

[Thermodynamics of weakly measured quantum systems](https://arxiv.org/abs/1508.00438), [quantum trajectory thermodynamics](https://arxiv.org/abs/1805.08305), [role of measurement](https://arxiv.org/abs/1607.02404), [continuous monitoring](https://arxiv.org/abs/2112.02019) and [conditional fluctuation theorems](https://arxiv.org/abs/2308.08491).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result on PC-899 (constructive protocol): direct bath-heat calorimetry, martingale test for conditional-energy revisions, reverse-process IFT for the designed Gibbs-probe + unital-meter interface, and instrument-level Choi compatibility obstruction. Requirement (iii) is met for bath heat but not per-run drive work or measurement energy, and common unravelings such as photodetection are not covered. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

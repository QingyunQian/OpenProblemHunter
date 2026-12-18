# Reconciling an impending configurational-entropy crisis with non-diverging relaxation times in supercooled liquids

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3231](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3231) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For local reversible dynamics I bound loss of a basin-readable structural signal by the basin entropy per cell times a causal volume. A second inequality tests whether intrabasin excitations have sufficient variance to mimic alpha relaxation. An activated example separates the two cases.

The result is a conditional thermodynamic and dynamical test for bulk three-dimensional systems. It does not establish a positive Kauzmann temperature for any material. Local decoding and stochastic locality are explicit hypotheses.

## Sources and relation to previous results

No matching solution issue found. The argument uses conditional independence and reversibility to obtain an entropy lower bound from structural decorrelation, without assuming a barrier law.

[Landscape thermodynamics and relaxation](https://arxiv.org/abs/2307.10143).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A causal-volume bound on structural relaxation at vanishing basin entropy. Connection between a possible positive-temperature entropy crisis, excitation-driven relaxation and discriminating joint evidence. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

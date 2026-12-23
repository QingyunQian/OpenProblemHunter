# Uniformly gapped parents for two-dimensional thermofield doubles

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12926](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12926) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For the stated ground-space requirement no clustering assumption is necessary. On side-$`L`$ squares I construct $\lfloor\sqrt L\rfloor$ independent commuting quasi-local projector constraints with unit gap and ground fraction $d^{-2\lfloor\sqrt L\rfloor}$ containing the exact purification. The proof applies also to noncommuting finite-range interactions.

The ground space is highly degenerate. This answers membership in a gapped sector exactly as formulated. It leaves uniqueness, bounded ground degeneracy, and a rapid sampler open. The construction uses half-temperature belief propagation, a sparse packing and a small exact rotation of projections.

## Sources and relation to previous results

No prior submission found for the card. The belief-propagation equation and complex-temperature filtering background are earlier work. I use a congruence on the positive Gibbs square root to transport subspaces and control a simultaneous exact commuting correction.

[Mixed-state topological orders](https://arxiv.org/abs/2405.02390), [quantum belief propagation](https://arxiv.org/abs/0706.4094), and [fast mixing and thermal phases](https://arxiv.org/abs/2611.17433).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Exact gapped sectors for arbitrary finite-temperature thermofield doubles. Whole question as stated, with a gap above a possibly degenerate ground sector. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

# Underlying dynamics for spontaneous localization with energy conservation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1805](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1805) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I improve the prefix error bound for a K-level battery packet to 2π⌈J/2⌉/(K+1) using a sine profile and a pair of controlled translations, where J is the matter energy span in ladder units. The bound applies to the joint record and state through the M fresh pointer steps.

I credit the energy-ladder and hidden-variable constructions and isolate the finite-resource calculation. This model uses a prepared ring that is exhausted after M steps. The universal state evolves unitarily and the conditional state uses actual pointer positions. No mass-density kernel, CSL dynamics or Diósi–Penrose law is derived.

## Sources and relation to previous results

No earlier solution issue found. The contribution is the combination of a deterministic internal record, a bounded energy-conserving lift, and a horizon-uniform record-and-state error bound.

[Problem background](https://arxiv.org/abs/2203.04231), [quantized noise energy](https://arxiv.org/abs/0804.3427), [energy-preserving lifts](https://arxiv.org/abs/1304.1060), [colored reduction](https://arxiv.org/abs/2405.01077). Uses standard Bohmian conditional states.

[Åberg](https://arxiv.org/abs/1304.1060), [Gambetta and Wiseman](https://arxiv.org/abs/quant-ph/0307078), and [Dürr, Goldstein and Zanghì](https://arxiv.org/abs/quant-ph/0308039).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

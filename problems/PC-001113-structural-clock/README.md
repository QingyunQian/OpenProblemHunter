# Why are ageing fluctuations time-reversible in material time?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1113](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1113) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I derive a centered third-order directional statistic for the split two-state probe and its inverse-square-root dilution in normalized independent sums. A finite preparation shift produces an asymmetry for a single split probe even after centering.

The split-probe model does not explain the reported single-particle and summed energy reversibility of the simulated binary Lennard-Jones liquid. I state that conflict directly and separate it from the sufficient orientation-sector model. Degeneracy, equilibrium preparation, common rate scaling and absence of feedback are assumptions. No identification of the experimental optical signals with this sector is made.

## Sources and relation to previous results

No prior solution found. The proposed mechanism predicts both clock additivity and signed reversal failures versus jump size, temperature and probe.

[Ageing data](https://arxiv.org/abs/2312.02395), [glass review](https://doi.org/10.1103/RevModPhys.83.587).

[Material-time study, Sec. VI and Fig. 5m–r](https://arxiv.org/abs/2312.02395).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

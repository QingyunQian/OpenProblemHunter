# Viable scalar-field dynamics for recombination-era variations of physical constants

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2480](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2480) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

A product target metric, nonlinear exponential potential and bounded source terms preserve a forward cone of field velocities. The action and initial cone give B = 0, a positive projection bound and a coupling-gradient bound. In the numerical example the resulting cap on the logarithmic shift is below 0.001256 under the stated expansion and clock cuts.

The general work inequality constrains trajectories. The added cone argument derives sufficient conditions on the action, sources and initial data for a specific family with transverse turning. It explicitly excludes strong late braking and a vanishing present speed in this family. Neither a universal exclusion nor a likelihood analysis is claimed.

## Sources and relation to previous results

No matching solution issue found. The single-field clock bound motivates a covariant extension to arbitrary field number, transverse forces, drift reversals and a finite budget for negative work.

[Vacher and Schöneberg on recombination and local drift](https://arxiv.org/pdf/2403.02256).

[Vacher and Schöneberg, Eq. (13) and Sec. II.3](https://arxiv.org/pdf/2403.02256) for the single-field momentum estimate and its escape mechanisms.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

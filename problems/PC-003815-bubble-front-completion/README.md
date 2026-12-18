# Bubble percolation and completion criteria in expanding spacetime and simultaneous multi-phase transitions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3815](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3815) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I reduce spanning to a time-independent radius law and give an exact nested connectivity test. I separate the volume and tolerance times, then solve a competing-front model with secondary conversion and an explicit bound on residual volume.

The connectivity threshold is specified by convergent limits, without a fitted numerical critical constant. The terminal set includes both stable colors. The model assumes equal front speeds and prescribed expansion.

## Sources and relation to previous results

No earlier submission found. I use Poisson void probabilities with an explicit scaling law and competing first arrivals to solve a specified three-product model.

[Transition review](https://arxiv.org/abs/2305.02357), [nucleation timescales](https://arxiv.org/abs/2608.30115), [Boolean percolation](https://arxiv.org/abs/math/0611369).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Marked bubble percolation and terminal-phase completion in an expanding radiation background. Spanning, comparison with the static prescription, physical-volume and tolerance tests and simultaneous multiphase completion. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

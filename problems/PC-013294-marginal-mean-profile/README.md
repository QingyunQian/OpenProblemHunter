# Near-universality of the maximum polymer drag-reduction limit

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13294](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13294) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A marginal energy and momentum balance eliminates the polymer viscosity from the selected shear. I derive an error envelope for departures, propagate it through pipe and channel area averages, and bound friction differences at matched bulk Reynolds number.

Conditional mechanism and falsifiable bounds. Limited stretch capacity, altered buffer matching and elastic energy injection can break the predicted agreement. The slope is not fitted to a universal numerical value.

## Sources and relation to previous results

No matching solution issue found. Beyond the marginal-balance picture I quantify the tolerable residuals and distinguish common slope, intercept and fixed-bulk-Reynolds-number friction.

[Marginal asymptote theory](https://arxiv.org/abs/nlin/0505010), [polymer drag review](https://arxiv.org/abs/1912.11524).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A residual test for marginal polymer transport and a fixed bulk Reynolds drag bound. Physical conditions for near-universal limiting mean flow and friction, including why fluctuating dynamics need not agree. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

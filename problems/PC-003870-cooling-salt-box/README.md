# Can post-overshoot cooling induce Atlantic overturning tipping?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3870](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3870) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The original monotone cooling-rate criterion assumes a nonnegative initial lag and a faster cooling response in the subtropical box. With a matched warming leg I obtain an explicit intermediate collapse window in the same closure, with recovery at both very fast and very slow returns.

The model uses a prescribed thermal contrast response and constant freshwater input. The associated lag sign is not derived for actual ocean circulation. I contrast this calculation with freshwater rate-induced tipping and with a published case in which faster decline promotes recovery. No threshold in an established AMOC model is claimed.

## Sources and relation to previous results

No matching solution issue found. I separate transient loss from irreversible capture under a common cooling path and fixed freshwater forcing.

[Rate tipping](https://esd.copernicus.org/articles/14/669/2023/), [AMOC overshoot boundaries](https://esd.copernicus.org/articles/16/1287/2025/).

[Ritchie et al. (2023), Fig. 4](https://esd.copernicus.org/articles/14/669/2023/) and [Earth System Dynamics (2025), Sect. 3, case A](https://esd.copernicus.org/articles/16/1287/2025/).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

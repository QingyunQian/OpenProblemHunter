# Can post-overshoot cooling induce Atlantic overturning tipping?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3870](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3870) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A salt-conserving two-box return experiment has two stable frozen states at every forcing. I compute the unique critical rate, a lock-in inequality, a no-transition regime and margins for internal variability. Unequal thermal adjustment creates the transient density loss.

Existence in a specified switching box model. It is not a critical-rate estimate for the real Atlantic or a claim that all models exhibit return tipping.

## Sources and relation to previous results

No matching solution issue found. I separate transient loss from irreversible capture under a common cooling path and fixed freshwater forcing.

[Rate tipping](https://esd.copernicus.org/articles/14/669/2023/), [AMOC overshoot boundaries](https://esd.copernicus.org/articles/16/1287/2025/).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exact cooling-rate threshold from unequal thermal adjustment and salt exchange. Box-model alternative with identical endpoints, variable return rate, initial salinity and thermal-state dependence, and bounded variability. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

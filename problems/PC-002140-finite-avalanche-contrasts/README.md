# Distinguishing four mechanisms of avalanche criticality in finite neural recordings

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2140](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2140) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I construct four representatives with identical censored baseline excursion laws and different responses to drive interruption, paired pulses and sustained gain offset. For a specified finite array and report model the combined classification error is below 0.001, including a dependent feedback process.

A proposed finite recording test for specified representatives. The initial feedback reset, feedback retention during intervention, refractory source and accuracy assumptions are explicit. It does not identify arbitrary neural models from exponents.

## Sources and relation to previous results

No earlier submission found on PC-2140. The sandpile excursion mechanism is established. I use it to match full baseline laws before a quantitative finite discrimination test.

[Four scenarios](https://pmc.ncbi.nlm.nih.gov/articles/PMC11117095/), [finite network scaling](https://arxiv.org/abs/2211.06296), [directed sandpile background](https://arxiv.org/abs/cond-mat/0202345).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Three finite interventions separating four avalanche mechanisms with matched excursion laws. The requested protocol and demonstration for matched representative models, leaving actual data as the downstream test. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

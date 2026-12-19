# When does adding ice nuclei to cirrus cause net cooling?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12977](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12977) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I derive a simultaneous suppression and crystal-number interval for a finite pulse and an exact robust counterpart for independent parameter ranges. The robust window can be empty even if each parameter choice has a feasible dose.

The critical suppression concept is prior work and the scene inequality is sign accounting. The sign change at 200 per litre follows from the chosen fractions. All examples are illustrative and uncalibrated. The atmospheric conditions and actual concentrations giving net cooling remain open.

## Sources and relation to previous results

No matching solution issue found. I join finite-time activation and residence effects to a scene inequality including newly cloudy columns.

[Global model sensitivities](https://acp.copernicus.org/articles/24/3217/2024/), [satellite-constrained radiative contrasts](https://acp.copernicus.org/articles/26/523/2026/).

[Gierens (2003), On the transition between heterogeneous and homogeneous freezing](https://acp.copernicus.org/articles/3/437/2003/).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

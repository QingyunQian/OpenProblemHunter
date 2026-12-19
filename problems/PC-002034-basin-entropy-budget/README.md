# When does liquid–crystal excess entropy track configurational entropy in the Adam–Gibbs relation?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2034](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2034) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I give a four-state example with three fixed basin partitions yielding identical excess entropy and heat capacity throughout a temperature interval. The enthalpy-entropy covariance and intrabasin response differ. The configurational-to-excess ratio can even have opposite temperature slopes.

The covariance identity and the minimax test specify what to measure. The added example shows why the calorimetric curve alone cannot supply those measurements. It does not estimate the missing terms for a particular glass former or explain an empirical success without a physical basin assignment.

## Sources and relation to previous results

No prior solution issue found. Beyond a small vibrational fraction at one temperature I give a window criterion and a quantitative failure witness.

[Configurational entropy review](https://arxiv.org/abs/1902.07679), [metallic glass calorimetry and vibrations](https://www.nature.com/articles/nphys4142).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

# When does liquid–crystal excess entropy track configurational entropy in the Adam–Gibbs relation?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2034](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2034) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I separate changes in the sampled basin population from intrabasin heat capacities. A signed covariance controls the ratio drift. A two-temperature extremal formula gives the optimal worst-case error in decades after recalibrating the Adam–Gibbs constant.

Fixed basin convention and metastable equilibrium. The test assumes the configurational Adam–Gibbs law and does not infer it from excess entropy. The two-basin calculation is illustrative.

## Sources and relation to previous results

No prior solution issue found. Beyond a small vibrational fraction at one temperature I give a window criterion and a quantitative failure witness.

[Configurational entropy review](https://arxiv.org/abs/1902.07679), [metallic glass calorimetry and vibrations](https://www.nature.com/articles/nphys4142).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A basin enthalpy covariance and a sharp tolerance for the calorimetric Adam–Gibbs substitution. Physical origin of the temperature dependence and a sharp decision test for substituting the calorimetric entropy. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

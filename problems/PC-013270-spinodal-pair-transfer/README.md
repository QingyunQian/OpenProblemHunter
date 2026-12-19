# A final-state momentum signature of spinodal clumping in heavy-ion collisions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13270](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13270) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I derive the harmonic attenuation factor and correct the event variance to 1/[M(M−1)]. With 32 accepted particles and a million events in each sample the null standard error is 4.49 × 10⁻⁵. I extend the variance to multiplicity-weighted samples and exhibit flow with identical one-particle marginals that mimics the signal.

The transfer factor uses independent tracer transport. I compare the observable to moving thermal sources, mixed events and the small count-fluctuation effects seen in UrQMD. A matched cascade calibration with correlated backgrounds is still missing. The corrected variance is checked by exhaustive enumeration using phases with the required first two moments.

## Sources and relation to previous results

No prior solution issue found. I use a pair-weighted azimuthal statistic and propagate its amplitude through an explicitly solvable hadronic stage.

[Spinodal signals](https://arxiv.org/abs/nucl-th/0406031), [momentum discrimination](https://arxiv.org/abs/1906.06562), [proton fluctuations](https://arxiv.org/abs/2211.13200).

[Randrup, Sec. III](https://arxiv.org/abs/nucl-th/0406031) and [the UrQMD fluctuation study](https://arxiv.org/abs/2211.13200).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

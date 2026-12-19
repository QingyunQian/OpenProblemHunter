# When does error cancellation yield accurate fundamental gaps in HSE06?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7043](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7043) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

For the nine original tabulated rows no common range loss yields the correct signs for both Ge and GaAs. Even optimizing the common term gives a worst error of 0.72 eV, attained at a loss of 0.38 eV. These are in-sample obstructions for the restricted form.

The leading term misses the GaAs, MgO and LiF errors by about 0.26, 0.33 and 1.18 eV respectively. The apparent success on Si, SiC and AlP rests on cancellation with an uncontrolled reference residual. No independent reference-error or finite-range certificate is available here for these solids. Their material-specific mechanism remains unresolved.

## Sources and relation to previous results

No earlier submission found. The dielectric comparison and benchmark gaps are taken from the cited literature. My addition is a projector-based leading range correction with a response bound and an explicit test of the signed compensation criterion.

[GKS and the total-energy gap](https://arxiv.org/abs/1608.06715), [dielectric mixing and Table I](https://arxiv.org/pdf/1009.4303), [dielectric range separation](https://arxiv.org/abs/1605.02812), [alternative references and zero-point shifts, Table II](https://arxiv.org/pdf/1901.00824), [HSE parameter convention](https://fhi-aims.org/uploads/manual/Ch3/S3.html).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

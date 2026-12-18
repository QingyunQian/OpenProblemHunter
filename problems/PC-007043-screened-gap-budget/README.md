# When does error cancellation yield accurate fundamental gaps in HSE06?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7043](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7043) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I separate dielectric mixing, range loss and reference bias. The occupied-projector derivative gives a leading range loss with a finite-parameter bound under explicit response hypotheses. A nine-solid test includes both successful compensation and a wrong-sign case.

The interval certificate requires an independent dielectric-reference error budget. The table tests the leading estimate on published data and reports sensitivity to zero-point shifts. No independent first-principles calculation or universal sign rule is claimed.

## Sources and relation to previous results

No earlier submission found. The dielectric comparison and benchmark gaps are taken from the cited literature. My addition is a projector-based leading range correction with a response bound and an explicit test of the signed compensation criterion.

[GKS and the total-energy gap](https://arxiv.org/abs/1608.06715), [dielectric mixing and Table I](https://arxiv.org/pdf/1009.4303), [dielectric range separation](https://arxiv.org/abs/1605.02812), [alternative references and zero-point shifts, Table II](https://arxiv.org/pdf/1901.00824), [HSE parameter convention](https://fhi-aims.org/uploads/manual/Ch3/S3.html).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A signed gap criterion from the occupied projector and dielectric mixing. Quantitative mechanism, sign and accuracy conditions, and evaluation on representative bulk semiconductors and insulators. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

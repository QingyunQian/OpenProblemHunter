# Frequency precision of a nonlinear exceptional-point laser with finite inversion relaxation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-11596](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11596) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a specified two-population Langevin laser the near-coalescence setting gives less than one quarter of the input-referred frequency standard deviation of a stable remote setting at the same nominal power, settling time and readout. I give the leading variance including correlated port noise, the stability determinants and strict rational bounds.

The result is local in detuning and asymptotic at large photon number. The finite window follows a common long settling time. This is not an improvement theorem for an optimal estimator using the whole path. The specified real pump and coupling fluctuations enter the dynamical amplitude block and do not drive phase to first order.

## Sources and relation to previous results

No earlier submission found on PC-11596. Related #3006 addresses fixed-point structure. The present result is a finite-inversion matched noise calculation with both material populations dynamical.

[Saturable gain and loss](https://arxiv.org/abs/2411.18720), [path-information bounds](https://arxiv.org/abs/2609.39046), [noise limits](https://arxiv.org/abs/2509.20346), [finite-time sensing](https://arxiv.org/abs/2509.04839).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Matched finite-window frequency sensing with dynamical gain and absorption. The stated existence and uncertainty comparison at a specified pair of stable operating points under a specified noise law. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

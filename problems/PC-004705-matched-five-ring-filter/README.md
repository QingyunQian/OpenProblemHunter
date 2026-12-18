# Topological disorder protection in compact few-ring photonic devices without a large spatial bulk

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4705](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4705) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A five-ring SSH interface and a conventional four-satellite filter have identical nominal complex transfer functions. With finite loss, common external ports, identical independent coupling errors and no retuning, the mean carrier drop power rises from 0.782104 to 0.976798 to six decimals rounded down. Yield at 95 percent power rises from 6/16 to 16/16.

A coupled-mode design comparison. The improvement is conditional on the specified off-diagonal disorder. The proof explains the sublattice index mechanism and includes loss. No fabrication data or universal superiority over conventional layouts is claimed.

## Sources and relation to previous results

No earlier solution found for PC-4705. SSH pinning is known. The contribution is a matched, isoresponse control with exact yield comparison.

[Ring topology review](https://arxiv.org/abs/2007.11807), [theta cavities](https://arxiv.org/abs/2607.09915), [synthetic SSH characterization](https://arxiv.org/abs/2609.21440).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Matched five-ring filters with a disorder yield increase from six to sixteen cases out of sixteen. The requested existence comparison for a specified compact device, fabrication model, calibration and observable. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

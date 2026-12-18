# Validity conditions for Reimann's Planckian relaxation-time formula in local quantum Hamiltonians

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2229](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2229) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Normalized nested commutators give a necessary and sufficient compact-window convergence criterion and a finite error certificate using a strip-to-disk expansion. In one dimension I obtain an explicit positive uniform error floor for fixed finite range, bounded scaled strength and controlled probe-to-signal ratio. Separate tests exclude transport and approximate-conservation bottlenecks.

The error floor excludes asymptotically exact agreement under the stated uniform bounds. It need not exclude useful accuracy. The finite tests can use volume-dependent parameters and include nonstationary preparations.

## Sources and relation to previous results

No earlier solution was found for this card.

[Reimann](https://arxiv.org/abs/1603.00669) for the benchmark, [thermalization overview](https://arxiv.org/abs/1712.08790), [equilibration timescales](https://arxiv.org/abs/1902.05486) and [one-dimensional complex-time locality](https://pmc.ncbi.nlm.nih.gov/articles/PMC10113381/) for the analyticity background. The word count is included in the proof.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A local moment test and a positive error floor for Planckian relaxation in chains. Whole problem under the operational definitions in the question. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

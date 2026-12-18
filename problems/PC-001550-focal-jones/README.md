# Three-dimensional generalization of Jones calculus and polarizing elements for nonparaxial fields

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1550](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1550) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

On a resolved nonparaxial angular spectrum with focal map F and invertible Gram matrix G, a Jones action is passive on every incident spectrum exactly when it contracts the inverse-G metric. I classify lossless retarders and idempotent polarizers, construct their optical networks and show a transverse-to-longitudinal swap saturating the axial intensity bound.

The example uses four equal-flux angular ports and checks independent input polarizations. The theory permits coherent mode mixing and dark outputs. It reduces to ordinary two-component Jones optics on the collimated bright subspace.

## Sources and relation to previous results

No prior submission found for this card. The target here is realization of linear actions with a power constraint.

[Nonparaxial polarization geometry](https://arxiv.org/abs/2008.02720) and [generalized polarization matrix approach](https://arxiv.org/abs/2505.16541) for the polarization background.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A sharp focal power metric for passive three-dimensional Jones transformations. Whole design and reachability question on the specified mode class. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

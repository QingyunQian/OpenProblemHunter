# PC-1730 · Work log

19 December 2026. Retrospective notes for this problem.

Checked the [statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/95f58999b1ead74c479e5d8ab19e7bd1d5e588a0/data/commons/p/86.json), official contribution index, both forms of the problem number and related terms in open and closed issues. No earlier solution for this problem was located.

A decoupled determinant would leave rank convergence untested. We bounded the CC map in determinant 1-norm and used the fact that one update can transmit information down by at most two ranks. A shrinking-radius orbital family supplies a finite-basis Coulomb example.

[Lee et al.](https://arxiv.org/abs/2208.02199), [Hassan et al.](https://doi.org/10.1007/s00211-023-01371-x), [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/0707.1894).

Ran `python3 -I submission/check.py` on a remote CPU host with CPython 3.12.3. Rational rank comparisons and positive-definiteness tests bounding the ground energy in an invariant pair sector. The diagnostic model is separate from the Coulomb example. See [the captured console output](check_output.txt). The mathematical result is analytic.

The preliminary screen and review used GPT-6.3 Astra at low and high effort, respectively, per supplied metadata. Codex assisted with source comparisons, mathematical development, tests and drafting. This is a partial work record. Private screening files and the complete session are excluded.

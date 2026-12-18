# Origin and universality of the pre-yield local-stability pseudogap

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1865](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1865) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a spatial point-rearrangement model I derive the transient exponent by killed-process duality and a half-line entrance law, including all resets. Initial margins alter prefactors, changes of activity can alter the exponent, and a heterogeneous preparation need not have a pure power.

An explicit independent-source model for pre-yield loading. Point elasticity and the event statistics are assumptions. The prediction is conditional, with counterexamples to inference from dimension and elastic decay alone.

## Sources and relation to previous results

No matching solution issue found. I use the established elastic-noise mechanism but prove a positive fixed-strain asymptotic including renewals and exhibit a no-pure-power preparation.

[Cauchy drift mechanism](https://arxiv.org/abs/1506.03639), [conditioned processes](https://arxiv.org/abs/math/0502012), [yielding review](https://arxiv.org/abs/2401.09385).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A finite-strain pseudogap theorem and preparations without a pure power. Existence, nonuniversality and preparation dependence before steady flow in a specified spatial theory of localized rearrangements. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

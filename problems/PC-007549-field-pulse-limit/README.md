# Field-theoretic classical–quantum limit with backreaction

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7549](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7549) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

A repeated momentum measurement with re-preparation realizes reciprocal scalar forces and the local Gaussian history weight. In the iterated time, ultraviolet and volume limits I construct a completely positive channel on the hybrid Schwartz Weyl algebra. The packet scale cancels from the instrument. The noise strength is independently chosen.

I withdraw the claim that this derives the Layton–Oppenheim limit for autonomous fields. The compensating coupling and the environmental drift are essential. I compare with Tilloy, give uniform Fourier tails and a volume prescription, and prove complete positivity directly by a residual Weyl dilation. The checks include a multimode sum and the generator inequality. Unsmeared energy density and a continuum trace-class state are outside the claim.

## Sources and relation to previous results

No matching solution issue found. I specify the quantum collision and feedback causing finite reciprocal forces and control the subsequent continuum limit on Weyl observables.

[Layton and Oppenheim](https://arxiv.org/abs/2310.18271), [covariant field path integrals](https://arxiv.org/abs/2302.07283), [environmental approach](https://arxiv.org/abs/2604.06891).

[Tilloy, measurement and feedback](https://arxiv.org/abs/2403.19748).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

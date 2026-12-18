# Hamiltonian-level criteria for mean-force equilibrium corrections and coupling regimes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-15135](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15135) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For the completed square with finite reorganization integral I bound the bare, weak and pinched-Gibbs errors using system matrices and scalar bath integrals. The strong-coupling trace distance is $O(\lambda^{-2})$ without a bath operator norm. Uniform jump-order tails settle every strict tolerance comparison by refinement, and one noncommuting continuum example certifies all four regimes.

The regime convention specifies the target trace distance and priority of acceptable approximations. The proof keeps degeneracies, bounds jump paths by their first two residence times, and also certifies when all three approximations fail. The weak-coupling and ultrastrong limits themselves are known.

## Sources and relation to previous results

No prior solution found for PC-15135. #332 studies dynamical return and #2800 treats an entropy principle. Here the question is an equilibrium error estimate from microscopic inputs.

[Trushechkin et al.](https://arxiv.org/abs/2110.01671) for the open problem and mean-force limits, [Cerisola et al.](https://arxiv.org/abs/2204.10874) for finite coupling, [Latune](https://arxiv.org/abs/2110.02186) for ultrastrong corrections and [Mean-Force Hamiltonians from Influence Functionals](https://arxiv.org/abs/2602.13146) for the influence-functional approach.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Certified finite-coupling tests for all four mean-force regimes. Whole question for the given completed square, finite counterterm and positive temperature. The operational accuracy is a parameter. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

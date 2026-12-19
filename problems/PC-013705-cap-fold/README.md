# When does a no-boundary Stokes change give classical Lorentzian evolution?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13705](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13705) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

At a stationary final scalar with V″ ≥ 0 the background is pure de Sitter. The regular Jacobi solution and its conserved Wronskian exclude an additional zero mode on the stated contour. The test extends to finitely many nonnegative spectator masses and a fixed angular cutoff.

The cap, saddles, fold and WKB classicality criterion are credited to the earlier works. Higher even couplings play no role at this order. Generic rolling final data and potentials without a stationary point there remain outside the analysis.

## Sources and relation to previous results

No earlier solution issue found. I use the known de Sitter fold and add a regular scalar shooting and determinant criterion and an explicit semiclassical gradient test for general higher even couplings.

[Solvable scalar examples](https://arxiv.org/abs/2112.07986), [no-boundary review](https://arxiv.org/abs/2303.08802).

[Di Tucci and Lehners on Robin boundary conditions](https://arxiv.org/abs/1903.06757) and [Hartle, Hawking and Hertog on classicality](https://arxiv.org/abs/0803.1663).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

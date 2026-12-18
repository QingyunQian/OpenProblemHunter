# When does a no-boundary Stokes change give classical Lorentzian evolution?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13705](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13705) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For analytic even potentials at a positive stationary value with nonnegative curvature, a monotonicity and Wronskian argument excludes a second scalar zero mode across the Airy fold. I specify the cap cycle, saddle change and a branchwise gradient bound.

Sufficient conditions at symmetry-point final scalar data in a specified local saddle sector. This does not classify arbitrary cycles or rolling final data.

## Sources and relation to previous results

No earlier solution issue found. I use the known de Sitter fold and add a regular scalar shooting and determinant criterion and an explicit semiclassical gradient test for general higher even couplings.

[Solvable scalar examples](https://arxiv.org/abs/2112.07986), [no-boundary review](https://arxiv.org/abs/2303.08802).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A scalar Jacobi test for a regular no-boundary fold and classical branch. Conditions on potential, cycle and data for onset of an oscillatory classical branch. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

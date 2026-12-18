# Disentangling hydrodynamic diffusive tails from the intrinsic local equilibration time

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2501](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2501) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give necessary and sufficient separation inequalities in a bounded-remainder model, quantify window and order sensitivity, and bracket the time at which hydrodynamics reaches a prescribed absolute accuracy. Without remainder control the same asymptotic series does not identify the exponential attribution. A local thermal spin model supplies explicit remainder bounds.

The identifiability result applies to equilibrium data independently of the generator. The worked example is a quantum Markov chain. The method does not assume a universal single-exponential residual or infer omitted-order bounds from fit quality.

## Sources and relation to previous results

No earlier solution found for PC-2501. The resolution criterion concerns inference from a single correlation with uncertainty in hydrodynamic subtraction.

[Planckian dissipation](https://arxiv.org/abs/2107.07802), [diffusive fluctuation bound](https://arxiv.org/abs/2310.16948), [local equilibration time](https://arxiv.org/abs/2602.17638).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exact resolution test for exponential relaxation under diffusive tails. When extraction is possible, precise ambiguity and window sensitivity, and the relation to a tolerance-defined onset. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

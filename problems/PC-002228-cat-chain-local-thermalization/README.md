# Semiclassical theory of thermalization for genuinely many-body quantum systems

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2228](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2228) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I extend both windows to an exact all-time formula. If R is the first label return up to sign and j is m modulo R, the normalized squared Hilbert–Schmidt norm of the m-step average is 1/(2R) + j(R−j)/(2Rm²). The largest possible mean square of the eigenstate expectation over all eigenbases is exactly 1/(2R).

The first-return phase is positive because the starting Weyl operator has odd order. This gives the late-time plateau and exact recurrence of the instantaneous observable. I compare the logarithmic estimate and operator front with previous work. The new block estimate applies to any local observable in a growing chain. Twisted traces control shrinking quasienergy arcs without dividing the leading variance rate by the arc length. The result is averaged and specific to this Floquet map. Static energy-resolved relaxation and generic chaotic families remain outside the result.

## Sources and relation to previous results

No previous solution found. I use torus quantization and the quantum-ergodicity averaging argument with a spatial propagation bound uniform over odd composite dimensions.

[Thermalization review](https://arxiv.org/abs/1712.08790), [many-body semiclassics](https://arxiv.org/abs/2205.02867), [cat lattices](https://arxiv.org/abs/2208.03267).

[Schubert, logarithmic quantum ergodicity](https://arxiv.org/abs/math-ph/0503045) and [Sommers, Huse and Gullans, Crystalline Quantum Circuits](https://arxiv.org/abs/2210.10808).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

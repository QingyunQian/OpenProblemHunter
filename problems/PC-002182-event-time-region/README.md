# Joint quantum measurement of energy and a particle's event time

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2182](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2182) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give a half-plane description in squared errors for arbitrary targets, with finite matrix tests and boundary attainment. For canonical half-line time the sharp product is $\hbar/2$, attained by a compressed two-pointer measurement. Gaussian smearing of the target yields an attained zero product on the same unbounded Hamiltonian, so there is no positive universal constant.

Errors are worst-input quadratic transport distances allowing infinite individual second moments. The general formula is an infinite intersection with each inequality specified by finite data and target integrals. The positive half-line result uses translations of finite test supports.

## Sources and relation to previous results

No earlier submission found for this card. I extend the finite transport-duality approach to unbounded real outcomes, then use the canonical full-line theorem for a special sharp example.

[Time and energy review](https://arxiv.org/abs/quant-ph/0105049), [arrival-time measurement](https://arxiv.org/abs/quant-ph/9911088), [finite-observable uncertainty](https://arxiv.org/abs/1604.00382), [Busch, Lahti and Werner](https://arxiv.org/abs/1312.4392) for the full-line sharp inequality.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The Wasserstein error region for general event times and a sharp half-line theorem. Whole question for worst-state Wasserstein-2 errors and finite target error pairs, including a formula for the optimal constant of any fixed pair admitting finite errors. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

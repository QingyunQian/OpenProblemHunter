# Modular residual-error criteria and non-Clifford extensions for spacetime-code fault tolerance

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1738](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1738) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A syndrome-memory isometry criterion bounds the accumulated half diamond error across changing codes. I prove a positive threshold in a specified biased repetition family with noisy reports and transversal Toffoli. A polynomial coefficient recurrence at fixed width evaluates the full coherent decoded channel, including arbitrary within-column faults.

The threshold has deliberately restricted noise axes, ideal nondemolition check action with noisy classical reports, and exact frame correction. The calculation covers a broader error class than the threshold. Three exact enumeration tests retain imaginary cross terms.

## Sources and relation to previous results

No earlier solution found on PC-1738. The proof uses standard isometric error propagation and repetition syndromes. I give explicit residual bounds and a coherent coefficient algorithm for changing-code gadgets.

[Gottesman](https://arxiv.org/abs/2210.15844), [spacetime fault tolerance](https://arxiv.org/abs/2609.39758), [tensor networks and symplectic geometry](https://arxiv.org/abs/2610.03429).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Composable syndrome isometries and exact coherent fault signatures across changing codes. The requested modular criterion, threshold conditions and scalable calculation on a stated non-Clifford family. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

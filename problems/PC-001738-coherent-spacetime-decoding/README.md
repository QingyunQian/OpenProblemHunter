# Modular residual-error criteria and non-Clifford extensions for spacetime-code fault tolerance

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1738](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1738) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** — settled: composable syndrome-memory isometry criterion across changing codes, polynomial-time fixed-width coherent fault recurrence for arbitrary within-column errors, and a repetition-code threshold under ideal nondemolition checks with classical report flips; open: a full circuit-level threshold including faulty syndrome extraction, check-storage errors, and phase faults for non-Clifford gadgets.

A syndrome-memory isometry criterion bounds the accumulated half diamond error across changing codes. Under ideal nondemolition checks and noisy classical reports ($p < 1/2, q < 1/2$, reducing to the classical repetition-code threshold), the biased repetition family with transversal Toffoli admits an explicit residual bound, while a polynomial coefficient recurrence at fixed width evaluates the full coherent decoded channel for arbitrary within-column faults.

The threshold has deliberately restricted noise axes, ideal nondemolition check action with noisy classical reports, and exact frame correction. The calculation covers a broader error class than the threshold. Three exact enumeration tests retain imaginary cross terms.

## Sources and relation to previous results

No earlier solution found on PC-1738. The proof uses standard isometric error propagation and repetition syndromes. I give explicit residual bounds and a coherent coefficient algorithm for changing-code gadgets.

[Gottesman](https://arxiv.org/abs/2210.15844), [spacetime fault tolerance](https://arxiv.org/abs/2609.39758), [tensor networks and symplectic geometry](https://arxiv.org/abs/2610.03429).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: composable syndrome isometries, exact coherent fault recurrence, and biased report-noise repetition threshold (circuit-level threshold with faulty syndrome extraction remains open). Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

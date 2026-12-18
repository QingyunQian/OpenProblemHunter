# Effect of a weak external heat bath on Floquet prethermal quasi-conserved quantities

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5162](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5162) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I reduce the weak-coupling Floquet map to an exact scalar recurrence including hidden modes, give norm bounds testing bath and isolated dominance, and characterize retention of initial charge by visible peripheral projections.

Controlled at fixed finite size in the weak-coupling limit. Steady-state criteria concern the kinetic map. Uniform estimates need the stated bounds and a uniform kinetic approximation for microscopic use.

## Sources and relation to previous results

No matching solution issue found. Starting from the standard secular map I give an observable-specific elimination, finite-error dominance tests and the precise preparation-dependent memory criterion.

[Floquet prethermalization](https://arxiv.org/abs/2212.00041), [open Floquet theory](https://arxiv.org/abs/2508.01783), [sideband stabilization](https://arxiv.org/abs/2607.16391).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A charge memory kernel and observable-level bounds for Floquet bath dominance. Stroboscopic relaxation law, competition of the two mechanisms and steady memory conditions. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

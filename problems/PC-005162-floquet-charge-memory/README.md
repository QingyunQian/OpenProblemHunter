# Effect of a weak external heat bath on Floquet prethermal quasi-conserved quantities

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5162](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5162) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

At fixed finite volume in the Floquet weak-coupling limit the scalar memory kernel is determined by the secular map. For a longitudinally driven nearest-neighbor Ising chain with independent transverse reservoirs I obtain an explicit sideband-weighted rate for the magnetization density, independent of the length at the kinetic-map level.

In this example the isolated charge is exactly conserved. The explicit rate and the map-level bounds do not justify taking the microscopic weak-coupling limit uniformly in volume. Competition with nonzero exponentially slow isolated prethermal heating at dense quasienergies is unresolved.

## Sources and relation to previous results

No matching solution issue found. Starting from the standard secular map I give an observable-specific elimination, finite-error dominance tests and the precise preparation-dependent memory criterion.

[Floquet prethermalization](https://arxiv.org/abs/2212.00041), [open Floquet theory](https://arxiv.org/abs/2508.01783), [sideband stabilization](https://arxiv.org/abs/2607.16391).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

# Cavity-driven softening of a large-wavevector charge-ordering mode

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14389) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A series near-field circuit couples to the zone corner of an artificial double-dot solid. The charge relaxation pole crosses zero at exactly the static ordering threshold. The equilibrium structure factor and a common-bath heating margin follow from the same positive capacitor Hamiltonian.

A theoretical platform in the shielded lumped-circuit approximation. The order transition is the thermodynamic limit of the specified model. Finite samples and parasitic circuit branches are discussed separately.

## Sources and relation to previous results

No earlier submission found for PC-14389. Finite-momentum proposals are prior work. I give an equilibrium circuit with a retained self-energy, thermal detailed balance and exact agreement of the dynamical and static thresholds.

[Cavity quantum materials](https://arxiv.org/abs/2112.15018) and [cavity tuning in a kagome metal](https://arxiv.org/abs/2607.27769). The card also credits a driven evanescent grating proposal.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A passive staggered resonator with a zone-corner charge instability and thermal margin. Existence of a cavity-controlled large-wavevector charge soft mode with a static ordered phase and an explicit temperature and radiation model. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

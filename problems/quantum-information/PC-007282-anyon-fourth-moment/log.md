# Research record for PC-7282

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Separated physical adaptive channels from their encoded unitary limits. Applied the finite fourth-moment subgroup obstruction on pairs of logical wires, then used compactness to obtain uniform compilation. Derived a binary endpoint description of every physical charge sector for a class specified by fusion rules. Checked two-block Pauli lift, commutators and measurement teleportation with finite exact arithmetic.

* 2026-12-31T06:36:04Z to 2026-12-31T06:36:04Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:36:20Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

[1] Bravyi and Kitaev, [Universal quantum computation with ideal Clifford gates and noisy ancillas](https://arxiv.org/abs/quant-ph/0403025), p. 1. For braid density versus adaptive universality see also [TQC 2025, article 5](https://drops.dagstuhl.de/storage/00lipics/lipics-vol350-tqc2025/LIPIcs.TQC.2025.5/LIPIcs.TQC.2025.5.pdf).

[2] Bannai, Navarro, Rizo and Tiep, [Unitary t-groups](https://arxiv.org/abs/1810.02507), classification of finite unitary 4-groups. See also [Universality verification for a set of quantum gates](https://doi.org/10.1103/PhysRevA.105.052602) on tensor commutants for given unitary gates.

[3] Bouland and Giurgica-Tiron, [Efficient Universal Quantum Compilation](https://arxiv.org/abs/2112.02040), inverse-free Solovay–Kitaev theorem.

[4] [Implementing arbitrary phase gates with Ising anyons](https://arxiv.org/abs/0911.2691) for the familiar Ising setting. For generalized Tambara–Yamagami fusion rules see [Liptrap](https://arxiv.org/abs/1002.3166).

## Scope

The general characterization is an infinite hierarchy of finite algebraic tests. It does not yield a finite list or a terminating algorithm for arbitrary categories. The fusion-rule subclass has a direct finite sufficient test. Universal approximation is on encoded inputs, with leakage charged as error. Precise scaling and protocol conventions are given in §1.

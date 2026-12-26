# PC-12103 · A certified finite cutoff and end-to-end circuit for a TeV proton packet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12103) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a 1 TeV spin-up lattice packet with 10 GeV longitudinal width the construction uses at most 2q+1 logical qubits and O(2^q [q+(q+log(1/ε))^4]) logical gates for squared fidelity 1−ε. A two-level energy bracket determines q and certifies the relative phases. There is one deterministic preparation and no vacuum call.

An explicit terminating bound targeting the full link Hilbert space of a finite Wilson lattice. It includes the boost, box, irrep cutoff, quark content and synthesis precision. The classical eigensolve is exponentially expensive.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

This is a worst-case logical resource upper bound. The lowest isolated level in each specified symmetry sector must be the proton. No quantitative gap or vacuum is given to the algorithm. The target is a longitudinal packet on a finite lattice. There is no continuum fidelity claim.

## Sources

[Lecture problem](https://arxiv.org/abs/2507.15840), [prior postselected construction](https://arxiv.org/abs/2501.13069), [recursive state synthesis](https://arxiv.org/abs/quant-ph/0407010), [Solovay–Kitaev](https://arxiv.org/abs/quant-ph/0505030).

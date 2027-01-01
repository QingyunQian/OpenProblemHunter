# Research session excerpts for PC-8434

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I reviewed the duration restriction in #7412 and tested the weaker requirement of spanning only attainable data. A gapped complement, a mass-regularized pair of Weyl models and an anomalous-bond Chern block give the three different compensation inputs.

## Earlier working manuscript

## Finite sets of waveforms
Use a vector of complex harmonic amplitudes. A topological band plus its scaled complement is trivial. Thus every constant-gap scaling difference is a trivial-stack difference. The time evolution of the scaled Hamiltonian is analytic even for pulses that are not analytic in time. The linear span is closed and the inverse function theorem can turn spans of derivatives into exact finite stack differences. For separated nodes use a doubled mass regulator, and for BdG test a fixed midpoint pairing with onsite normal levels and a nontrivial Schur complement.

## Recorded events in the coordinating session

**2027-01-01 02:59:07 UTC** · Problem and sources

    Read PC-008434 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/421.json. Identifying topological band and superconducting phases by high-harmonic diagnostics

**2027-01-01 02:59:45 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-8434 and PC-008434. Search hits by issue number: 7412.

**2027-01-01 03:00:46 UTC** · Literature and priority check

    finite pulse universal high harmonic spectroscopy impossible topological solids trivial Chern topology superconductors current fixed pairing Peierls model strong field general equal durations | Sources requested https://arxiv.org/abs/2303.17300 https://arxiv.org/abs/2101.09882 https://arxiv.org/abs/2202.03547 | Document searches https://arxiv.org/pdf/2303.17300 Kitaev

**2027-01-01 03:01:16 UTC** · Literature check

    lattice BdG superconducting chiral p wave field current Peierls pairing center mass vector potential no phase nonlocal pairs gauge covariant anomalous hopping charge conservation multiband superconductor Chern class D bulk boundary · https://arxiv.org/abs/1002.3895 https://arxiv.org/abs/1509.02295

**2027-01-01 03:01:33 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:04:14 UTC** · Manuscript review

    I checked analytic continuation in the energy scale with the initial projector fixed, relative openness inside the derivative span, and the determinant of the doubled Weyl block. In the pairing model the two auxiliary holes add 2+cos(kx)+cos(ky) to −3 and the two auxiliary electrons subtract the same quantity from 3. No off-diagonal normal hopping enters the current.

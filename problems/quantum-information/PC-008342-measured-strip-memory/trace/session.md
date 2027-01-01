# Research session excerpts for PC-8342

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I generalized the qubit support rule using two operator representations, then replaced the discrete rank example by a continuous orbit and distinguishing suffixes.

## Earlier working manuscript

## Edge support
Work on scalar and traceless operator spaces rather than a particular Pauli alphabet. Independent rotations on each unmeasured leg give inequivalent irreducible matrix coefficients, so a nonzero contracted block survives generically. Treat adjacent measured bonds as a single tensor before using this rule. Investigate what information a continuous spatial algorithm must retain.

## Recorded events in the coordinating session

**2027-01-01 02:59:06 UTC** · Problem and sources

    Read PC-008342 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/417.json. Two-point correlations in measured dual-unitary circuits with unrestricted gates

**2027-01-01 02:59:46 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-8342 and PC-008342. Search hits by issue number: 6440.

**2027-01-01 03:09:28 UTC** · Literature and priority check

    measured dual unitary circuits exact correlator generic gates two-site projectors transfer bounds operator spreading 2026 | Sources requested https://arxiv.org/abs/2207.00025 https://arxiv.org/abs/2505.11489 | Document searches

**2027-01-01 03:10:39 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:12:39 UTC** · Earlier argument

    Read https://github.com/fykuang02/PC-8342/blob/v1/README.md for the qubit route, normalization and the linear-memory bound.

**2027-01-01 03:12:39 UTC** · Manuscript review

    Checked the two distinct permutations over composite q, the adjoint coefficient argument including fixed rotations, and the local control section and eigenvalue multiplicities. The obstruction concerns continuous prefix states.

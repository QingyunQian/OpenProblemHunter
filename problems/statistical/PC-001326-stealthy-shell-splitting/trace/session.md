# Research session excerpts for PC-1326

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Used one common decomposition to compare successive solution sets. Isolating the equality case of the sampling bound made it possible to show actual splitting in a single shell.

## Earlier working manuscript

## Two-shell test
Fix the translation by one particle. On the long side of a rectangular torus force a regular polygon, then view the other phases as a unimodular sequence indexed by polygon position. Let the mixed shell delete symmetric low frequencies. When the remaining support is shorter than a semicircle the extreme cyclic autocorrelation forces a single Fourier mode. Track surviving slopes from the first transverse shell. For general boxes use polynomial cells with an incidence map between cutoffs.

## Recorded events in the coordinating session

**2027-01-01 03:46:46 UTC** · Problem and sources

    Read PC-001326 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/66.json. Connectivity of the stealthy hyperuniform ground-state set as constraints increase

**2027-01-01 03:46:47 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-1326 and PC-001326. Search hits by issue number: 10232, 11250, 6664, 8252.

**2027-01-01 04:02:43 UTC** · Literature and priority check

    stealthy configurations connectivity stacked sliders reciprocal constraints ground state topology rectangular torus paths Steiner | Sources requested https://arxiv.org/abs/1503.06436 https://arxiv.org/abs/2609.22365 https://doi.org/10.1103/physrevresearch.5.033190 | Document searches

**2027-01-01 04:05:36 UTC** · Manuscript review

    Checked the Nyquist equality case by reciprocal-root selection, the degree bound on both sides, tied axial shells and the permutation quotient.

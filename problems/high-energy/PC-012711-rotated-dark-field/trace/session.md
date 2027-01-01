# Research session excerpts for PC-12711

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I separated the absolute overlap requirement from the angle-dependent polarization measurement and added tests of the common-mode assumption.

## Earlier working manuscript

## Absolute calibration
Treat summed and difference amplitudes as the coordinates. A common unknown scale leaves a ray even with ideal counts. A polarization leak can be fitted using an aligned pulse run with vanishing flip. Probe a strategy using angle reversal to recover an interference term instead of relying on a weak flip count.

## Recorded events in the coordinating session

**2027-01-01 02:53:30 UTC** · Problem and sources

    Read PC-012711 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/635.json. Separate laboratory measurements of the two Heisenberg–Euler coefficients

**2027-01-01 02:53:30 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-12711 and PC-012711. Search hits by issue number: none.

**2027-01-01 02:54:39 UTC** · Literature and priority check

    vacuum Heisenberg Euler determination birefringence dark field preserving flipped photons QED signal HiBEF 2026 precision backgrounds | Sources requested https://arxiv.org/abs/2207.09866 https://arxiv.org/abs/2610.39867 https://arxiv.org/abs/2611.04531 | Document searches https://arxiv.org/pdf/2207.09866 photons · https://arxiv.org/pdf/2610.39867 background

**2027-01-01 02:55:09 UTC** · Primary source

    Reviewed measurements and limitations in arXiv:2207.09866 near PDF lines 715,790,880

**2027-01-01 02:56:26 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 02:58:59 UTC** · Literature check

    "Dark-field Search for Quantum Vacuum Signals" 116 eV counts on off polarimetry HiBEF 2610.39867 · https://arxiv.org/abs/2506.11649 https://arxiv.org/abs/2406.10342

**2027-01-01 03:10:07 UTC** · Manuscript review

    Checked the signs of both projections, the factor four in the absolute scale, Poisson background counting and the singular limits of a gray detector and a fully incoherent beam.

## Revision · 2027-01-01 06:10:52 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17735#issuecomment-8273197143)

Separated readout identities from a field-coherence test, required calibrated axes and no uncorrected mixing, and checked the 52,441 pump-off shots against the data description.

Identifiability, calibration, precision and falsification tests for a proposed variant of the two-channel measurement.

# Research session excerpts for PC-9835

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I used support geometry to control the positive part of the error pointwise. Coherent fault tails are handled before measuring the score.

## Earlier working manuscript

## Local noise
At the level of the tested circuit a stochastic local output channel has a geometric projection on the ideal probability vector. Separate the effects of a reversible component and calibrated bias. Aim for a sharp sample certificate for general correlated readout without a distributional hypothesis on the ideal circuit.

## Recorded events in the coordinating session

**2027-01-01 03:46:39 UTC** · Problem and sources

    Read PC-009835 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/491.json. When does linear cross-entropy benchmarking bound sampling error?

**2027-01-01 03:46:40 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-9835 and PC-009835. Search hits by issue number: 2590, 2586, 4444, 2725, 4329.

**2027-01-01 03:47:32 UTC** · Literature and priority check

    linear cross entropy benchmarking total variation bounds noisy quantum circuits local coherent faults Walsh readout noise | Sources requested https://arxiv.org/abs/2206.04079 https://doi.org/10.1007/s00220-024-04958-z | Document searches

**2027-01-01 03:48:21 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:55:28 UTC** · Manuscript review

    Checked the isometry pinching norm, the gain set bound without a factor of support size, half-diamond budgeting, and the failure at distance equality.

## Revision · 2027-01-01 06:05:32 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17767#issuecomment-8273398322)

Identified the original easy uniform ensemble. Added a phase-dependent interference ensemble with explicit probabilities, early-fault accounting and a simultaneous cutoff bound for tiny masses.

A pointwise XEB certificate for a known separated measured support with a fault-cone or coherent-tail bound. No certificate for arbitrary unrestricted dense outputs.

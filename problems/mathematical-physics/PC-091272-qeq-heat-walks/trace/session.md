# Research session excerpts for PC-91272

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The proof uses the heat semigroup to sum the continuous part of a Neumann expansion before enumerating its atomic transitions. This avoids discretizing the field into a number of choices per step that would grow with the required accuracy. A sampling estimate isolates the only use of the covering hypothesis.

## Recorded events in the coordinating session

**2026-12-31 22:23:32 UTC** · Problem and baseline

    Read PC-091272, the N-dependent rational and uniformity conventions and the proposal linked as #10970. Earlier GitHub search found only that proposal. The partial target is arbitrary inputs with a fixed upper bound on the covering radius, including arbitrary separated, disordered positions and variable hardnesses.

**2026-12-31 22:23:32 UTC** · Proof construction

    Short-range positive difference of the Coulomb kernel and a heat resolvent. Keep the constant field as the neutrality multiplier. Eliminate complete heat excursions in the walk sum to avoid a growing spatial alphabet.

**2026-12-31 22:23:33 UTC** · Literature search

    Periodic QEq, uniform threshold circuit arithmetic, locality and screening under bounded holes.

**2026-12-31 22:26:22 UTC** · Manuscript review

    Checked the Fourier identity for all nonzero modes with 2b=a+1. The constant field equation is exactly neutrality, and the constant term of B acts trivially there. Packing is applied on the periodic lift, including images. The weighted path estimate controls omitted absolute weights after the separate norm truncation. Each integer displacement uses unary cost bounded by the corresponding physical step plus a constant. The scalar bit precision is fixed after the word count. At N=2 the final bound is already below 1/16.

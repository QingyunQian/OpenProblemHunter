# PC-91173 · Two opposite caps are the unique optimal coatings at every sufficiently small budget

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91173) · partial result

For all sufficiently small q>0, **every** minimizing measurable coating is a pair of opposite fully reflecting caps of total area fraction q, up to rotation and null sets. With $S=\frac12\log(2/q)$ the minimum decay exponent is $S+q(S-1)/4-(32\sqrt2/(45\pi))S q^{3/2}+O(S^2q^2)$.

This proves exact equality of the axial and unrestricted problems on an interval adjacent to zero. It also identifies the optimal profile there. The even kernel has a cusp, so I compare the optimizer to its rotations using a center defined by its eigenfunction and a small Lipschitz remainder.

The small-budget interval is asymptotic, with no explicit upper endpoint. The intermediate budgets between here and the transition regime remain open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Zhang and Cui, #10593](https://github.com/OpenRSI-Foundation/physics-commons/issues/10593) established antipodal symmetry, the threshold condition, a near-transition interval with axial optimizers, and the leading small-q asymptotic with concentration. I use these inputs. The shrinking support estimate, exact small-budget uniqueness and higher-order terms are new here.

[Zhang and Cui, pinned note, ``5–6, 10, 17](https://github.com/DelicateNorman/spherical-room-coatings/blob/4debcb7a76495c3fbc26691a7cc2d6462510898d/proof.md), [Hanyu](https://arxiv.org/abs/2610.21826v4) and [Scerbo et al.](https://arxiv.org/abs/2412.04534v3) for physical context.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

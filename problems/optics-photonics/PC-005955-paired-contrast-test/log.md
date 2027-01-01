# Research log for PC-5955

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the published asymmetric example with two inversions for the same measured quantities and derived a lower bound usable with binned asymmetries.

## Verification

Checked which opposite end contaminates each spectrum, the round-trip denominator, monotonicity at fixed contrast, and the zero-return mirror limit. No unreported line intensities were used.

## Scope

The published mirror and asymmetric examples permit qualitative falsification. I have no calibrated four-line counts per dot for a quantitative population fit and cannot assign a unique microscopic cause. The return bound assumes incoherent, polarization-independent intensity feedback.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005955/)

- [Measured W1 spectra](https://arxiv.org/abs/2305.11082)
- [Supplementary measurements](https://journals.aps.org/prresearch/supplemental/10.1103/PhysRevResearch.6.L022065/Supplementary.pdf#page=9)

## Revision · 2027-01-01 06:18:43 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17741#issuecomment-8273203151)

Read both panels of Fig. S5, propagated explicit resolution brackets and added a coherent amplitude fit violating the incoherent minimum. Distinguished the histogram information from signed dot pairs.

Graphical four-peak and histogram comparison for W1, with coherent and incoherent alternatives and explicitly conditional uncertainty bounds.

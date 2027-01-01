# Research log for PC-4763

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The comparison began with a soft component at the published quiescent scale. I checked robust identifiability by matching the entire response-folded intensity, then relaxed coordination and compared the resulting point processes. The color covariance bound states precisely what a restriction on unresolved multiplicity would buy.

## Verification

Meyer et al. Table 3 column 5 gives 3.23 in units of 10⁻⁷ cm⁻² s⁻¹ for 3C 279. The pulse areas are half the sum of adjacent spacings and the paired spectra cancel pointwise. The extra rates in the shared singleton coupling are bounded by the second moment with coefficients 1 and 1/2. A 0.01 total variation bound controls any rejection event including a detection pipeline.

## Scope

This resolves the requirement and robust separability question negatively over the class in the statement. It cannot decide whether there is in fact such an emitter. This is a theorem applying to every realization of the specified LAT observation, without an event-file refit. Fixed extrapolations of the flare law or independent lower limits on single-event fluence are stronger hypotheses.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004763/)

- [Official PC-004763 statement and source notes](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/238.json).
- [Meyer et al., Sec. 2.1 and Table 3](https://arxiv.org/pdf/1902.02291), [Pacciani on temporal clustering](https://arxiv.org/abs/2104.01265) and [flare luminosities and durations](https://arxiv.org/abs/2507.03494).
- [Malyshev and Hogg on faint-source photon statistics](https://arxiv.org/abs/1104.0010).

## Prior work on this problem

Meyer et al. estimate a quiescent level for 3C 279. Pacciani studies flare populations and incompleteness. Multiphoton statistics for unresolved sky sources are established. I compare entire marked arrival laws at one variable source, exhibit a pathwise equal-likelihood construction and bound finite-sample discrimination for independent subthreshold events. The issue search returned a source-note challenge for this ID and no earlier solution.

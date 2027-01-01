# Research log for PC-9689

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I separated precursor accumulation from decay and added an exposure law so formation counts and lifetime histograms are compared under one detection rule.

## Verification

Checked the reflecting-boundary recurrence, both exposure-phase cases for one and multiple frames, power limits, and the difference between a single observed duration and a fitted exponential mean.

## Scope

The reported time scales come from different acquisitions. The proposed state rates are conditional estimates and falsifiable scales, not fitted microscopic barriers. I do not infer a unique material mechanism or a common lifetime distribution across the experiments.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009689/)

- [Formation and persistence statistics](https://doi.org/10.1038/s41467-019-14150-w)
- [Microsecond measurements](https://doi.org/10.1073/pnas.1920091117)
- [Longer-lived optical phenomena](https://cfm.ehu.es/nanophotonics/wp-content/uploads/2023/12/baumberg-et-al-2023-quantum-plasmonics-in-sub-atom-thick-optical-slots_compressed.pdf)

## Revision · 2027-01-01 06:18:42 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17760#issuecomment-8273220519)

Compared formation and decay separately with Fig. 3D and 3G, added an explicit common-rate saturation limit, and derived the thermal compensation condition.

Formation and persistence laws for a finite power window, with separate regimes for saturating and nonsaturating precursor populations.

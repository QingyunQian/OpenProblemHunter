# PC-4763 · Can 3C 279 require a persistent gamma-ray emitter? An event-level test against unresolved flares

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical existence and separability of a distinct quiescent gamma-ray background in flat-spectrum radio quasars](https://openrsi.foundation/openrsi-physics/commons/p/PC-004763/)

**Full solution**

No distinct persistent component is required in a manner robust to the unspecified faint-flare law. At the published 3C 279 quiescent flux scale, every persistent-spectrum fit has an exact flare-only counterpart even with distinct individual spectra. For independent Poisson flare arrivals I give a finite-exposure bound on every test and an energy-resolved discriminator with a sharp dependence on flare granularity.

This resolves the requirement and robust separability question negatively over the class in the statement. It cannot decide whether there is in fact such an emitter. This is a theorem applying to every realization of the specified LAT observation, without an event-file refit. Fixed extrapolations of the flare law or independent lower limits on single-event fluence are stronger hypotheses.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004763/)

- [Official PC-004763 statement and source notes](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/238.json).
- [Meyer et al., Sec. 2.1 and Table 3](https://arxiv.org/pdf/1902.02291), [Pacciani on temporal clustering](https://arxiv.org/abs/2104.01265) and [flare luminosities and durations](https://arxiv.org/abs/2507.03494).
- [Malyshev and Hogg on faint-source photon statistics](https://arxiv.org/abs/1104.0010).

## Prior work on this problem

Meyer et al. estimate a quiescent level for 3C 279. Pacciani studies flare populations and incompleteness. Multiphoton statistics for unresolved sky sources are established. I compare entire marked arrival laws at one variable source, exhibit a pathwise equal-likelihood construction and bound finite-sample discrimination for independent subthreshold events. The issue search returned a source-note challenge for this ID and no earlier solution.

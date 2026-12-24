# PC-5093 · A contractive temporal entanglement certificate with a charge-covariant classical reference

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Quantitative mediator non-classicality bounds from gd-continuous temporal entanglement measures](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5093)

**Full solution**. A two-time, initially uncorrelated qubit protocol with a maximally mixed probe, fixed Lüders instruments and no intervening setting-dependent control.

The half-diamond distance to the convex hull of entanglement-breaking and charge-covariant channels is a witness-specific temporal monotone. Probe correlations alone certify at least $`3(\sqrt3-1)/(16\sqrt2)`$ in an explicit charge-conserving experiment. A separate cross correlator certifies at least $`1/4`$ distance from covariant mediation.

This is a resource measure relative to a restricted charge reference. A zero value does not imply separability of the temporal Choi state. Allowing unrestricted direct rotations or memory of settings would invalidate the mediator inference.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

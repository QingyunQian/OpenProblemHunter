# PC-8696 · Longitudinal registry of dilute Wigner ribbons has scaling dimension of order inverse width

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Longitudinal locking of dilute Wigner stripes at zero temperature](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8696)

**Full solution**. Zero-temperature wide-stripe asymptotic within stable quantum elasticity, for identical commensurate strips with nonzero nearest-neighbor registry. Includes transverse bending at harmonic order and the leading geometric strain correction.

The sliding fixed point is unstable. For width $`W`$, longitudinal reciprocal vector $`G`$, relaxed areal modulus $`Y`$ and areal inertia $`\rho`$, the nearest-stripe dimension approaches $`\hbar G^2/(2\pi W\sqrt{\rho Y})`$ in the regular dilute limit. Locking can occur exponentially far beyond the stripe spacing. The limits of infinite separation and infinite observation length need not commute.

This answers the wide limit with finite bulk elastic constants, weak dislocations and a regular long-wavelength line response. It is not a microscopic proof that the stripe state exists or that an arbitrary finite-width strip near melting is stiff.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

# PC-1946 · A finite-domain kinetic memory kernel with a passive open Maxwell realization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Real-space frequency-dependent nonlocal kinetic-energy functional for quantum hydrodynamic nano-optics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1946)

**Full solution**. Construction and spectral prediction in linear orbital-free propagation. The reference metal is a time-reversal-invariant independent-particle ground state with self-consistent induced Maxwell field, in the electric longitudinal material subspace.

An auxiliary oscillator resolvent gives a complex nonlocal kinetic potential directly on density cells. A Schur complement separates hidden kinetic poles from radiation. Even a lossless finite reference then has calculable scattering widths. I give the outgoing spectral equation and a two-line example with different widths.

The setup can be as expensive as a one-time orbital calculation. It requires a representable density, a chosen electron mass and confinement model, and suitable spatial resolution. It does not predict missing phonon or disorder loss. No universal experimental accuracy or continuous irreversible broadening from a discrete electronic spectrum is assumed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

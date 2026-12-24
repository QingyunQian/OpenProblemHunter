# PC-8445 · A cubic thermal fingerprint of Majorana cones in a slab harmonic spectrum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[High-harmonic emission from a three-dimensional Majorana surface cone](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8445)

**Full solution**. Explicit class-DIII lattice slab, normal incidence, rigid order parameter, fast intense infrared pulse. The diagnostic is the thermal difference of odd harmonic intensities for two linear polarizations.

For four layers and spin-orbit ratio one half, the dimensionless x sheet-current coefficient is about 0.45827 at zero temperature. Its leading thermal increment from the two surface cones is $`2\zeta(3)\theta^3/(3\pi)`$, while gapped states give exponentially small increments. The y response lacks that cubic term. No otherwise forbidden harmonic is required.

This is a model prediction at fixed pairing in the fast-drive regime, without collective gap dynamics, propagation or temperature drift of material parameters. The temperature law is for the leading fast-pulse coefficient, with an explicit joint limit. An optional NumPy script reproduces the slab quadrature.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

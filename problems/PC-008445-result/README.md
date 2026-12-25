# PC-8445 · Polarization contrast of the cubic thermal current in a four-layer Majorana slab

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[High-harmonic emission from a three-dimensional Majorana surface cone](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8445)

**Partial result**. Explicit class-DIII lattice slab, normal incidence, rigid order parameter, fast intense infrared pulse. The diagnostic is the thermal difference of odd harmonic intensities for two linear polarizations.

Only in the frozen-occupation limit $`W/(\hbar\omega)\to0`$ does the x coefficient $`K_x(0)\simeq0.45827`$ acquire a leading increment $`2\zeta(3)\theta^3/(3\pi)`$ while the cubic term in y vanishes. At finite frequency both can be cubic. For four layers, $`r=1/2`$ and four cycles, the computed y/x ratios of cubic **current** amplitudes at the fundamental are 0.00974, 0.13316 and 0.45467 at drive ratios 0.005, 0.02 and 0.05 respectively. At 0.005 and 0.010 the first and third harmonics both have ratios below 0.1, but already the fifth fails this contrast test. These are sampled points. A finite-frequency absolute intensity prediction needs the complex zero-temperature background as well.

This is a model prediction at fixed pairing in the fast-drive regime, without collective gap dynamics, propagation or temperature drift of material parameters. The analytical intensity argument is for the frozen limit. The finite-drive calculation concerns thermal current amplitudes. An optional NumPy script reproduces the slab quadrature.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library and g++ with C++17) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

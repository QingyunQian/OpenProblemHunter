# PC-6629 · Discrete gyroscopic interference of a noisy asymmetric rotor with a pole expansion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Semiclassical theory and stochastic unravelling of quantum nanorotors across billions of angular-momentum states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6629)

**Full solution**. Strong alignment by rapid spin about a principal axis. A reduced action and phase model, stochastic magnetic torque and comparison to the full quantum evolution in the occupied sectors.

Keeping the discrete spin action but treating transverse wobble about a classical pole yields a one-index evolution. For the stated asymmetric rotor, the simplest version has normalized complex fringe error below 0.0015 at all 101 sampled times for each of four packet pairs. The next spacing shift approaches 0.0003334 in the chosen frequency units.

This is the aligned high-spin regime of a marked rotor, without body-axis identification under rotations. It does not treat a generic cold librator released from a trap. The noise is uniform field jitter acting on a magnetic moment proportional to angular momentum. A gas-collision approximation is not assumed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

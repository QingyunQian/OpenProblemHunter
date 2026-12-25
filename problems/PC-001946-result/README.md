# PC-1946 · An orbital-response realization of a density-cell memory kernel with an open Maxwell port

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Real-space frequency-dependent nonlocal kinetic-energy functional for quantum hydrodynamic nano-optics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1946)

**Partial result**. Partial result reformulating an independent-particle response. An orbital-free construction of the kernel from the ground-state density alone remains open.

The matrices $`A,C,H`$ in $`K(z)`$ are built from occupied and empty orbitals and their gaps in the reference potential. A two-level example with chosen $`A=H=5,C=1`$ gives a leading small-source linewidth ratio 3:2. No far-field resonance spectrum of a finite metal has been computed from its ground-state density.

The setup can be as expensive as a one-time orbital calculation. It requires a representable density, a chosen electron mass and confinement model, and suitable spatial resolution. It does not predict missing phonon or disorder loss. No universal experimental accuracy or continuous irreversible broadening from a discrete electronic spectrum is assumed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

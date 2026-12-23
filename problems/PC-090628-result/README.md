# PC-90628 · Extensively many exact spin-ice excitations within a volume-independent cubic energy window

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Volume-uniform inverse-length gap scaling for the full weak-transverse-exchange quantum spin-ice Hamiltonian](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90628)

**Partial result**. A finite-volume spectral bound uniform in volume, at the ring-exchange scale. The inverse-length law remains open.

For sufficiently small positive $`\lambda`$ and all large even $`L`$ there are at least $`cL^3`$ excited eigenvectors, counting multiplicity, in $`(E_0,E_0+C J_{zz}\lambda^3]`$ with absolute positive constants. In particular the first distinct gap is bounded above by $`C J_{zz}\lambda^3`$ even when volume is arbitrarily large at fixed coupling.

The energy window need not shrink with volume. Counting eigenvectors does not imply different eigenvalues, identify a photon, or give a positive lower bound on the gap.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

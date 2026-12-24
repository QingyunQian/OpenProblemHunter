# PC-4576 · Signed occupation diagrams for interacting Floquet kicks in all seven additional symmetry classes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Many-body diagrammatic spectral form factor across the ten-fold Altland-Zirnbauer symmetry classes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4576)

**Full solution**. Exact finite-time random-phase construction in AIII, BDI, CII, D, C, DIII and CI. The phase ensemble is explicitly specified in each class.

Replace equal visit multisets by equality of signed orbit counts. A Fourier recursion sums the weighted diagrams, including repeats and the disconnected part. Opposite visits can cancel within a single trace. Ordinary two-trace permutation pairing already misses terms at time two.

The result is exact for the given quenched kick ensembles. It does not presume a universal large-system ramp, spatially local random phases, or independent quasienergies. The symmetry operators act on the many-body Hilbert space.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

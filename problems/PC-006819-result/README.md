# PC-6819 · A smeared finite-host force and torque trace with a fixed reference convention

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Singularity-free fluctuational-electrodynamics formulation of non-equilibrium forces and torques in lossy ambient media](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6819)

**Partial result**. Partial prescription at fixed smearing, mesh and host extent. The infinite-host and vanishing-width limits and identification with the continuum lossless-host trace of Reid et al. remain open.

Use the positive real part of the homogeneous host permittivity as the reference, with permeability fixed. The excess polarization determines the inclusion force and torque. The host is separately tagged and noisy. At regular frequencies a fixed finite matrix has a continuous zero-loss limit with an incident bath. This is not a continuum or infinite-host limit.

The reported force is on specified tagged polarization degrees of freedom, with a fixed microscopic form factor. It excludes buoyancy and mechanical contact stresses. It is not a unique cutoff-independent division of momentum at an ideal local absorbing interface. The thermal prescription below uses a zero-temperature subtraction.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

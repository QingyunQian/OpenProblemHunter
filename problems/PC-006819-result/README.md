# PC-6819 · A tagged-current force and torque prescription with an absorbing host bath

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Singularity-free fluctuational-electrodynamics formulation of non-equilibrium forces and torques in lossy ambient media](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6819)

**Full solution**. A regulated fluctuating-current prescription for passive reciprocal electric media, with an explicit mechanical partition, frequency and spatial resolution, host noise, and a lossless-host limit.

Resolve inclusion and host polarization separately against a real reference dielectric. Translation and rotation tests of a smeared Maxwell solution give finite force and torque traces. The host gets its own mechanical term and carries away far momentum in the bulk absorption limit. A finite-matrix optical identity keeps the incident bath when the host loss goes to zero.

The reported force is on specified tagged polarization degrees of freedom, with a fixed microscopic form factor. It excludes buoyancy and mechanical contact stresses. It is not a unique cutoff-independent division of momentum at an ideal local absorbing interface. The thermal prescription below uses a zero-temperature subtraction.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

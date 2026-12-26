# PC-5375 · A mass-linear absorptive instrument on a nonstandard transport field

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A relativistic flash model with a mass-linear nonrelativistic rate](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5375)

**Partial result**. The model uses a nonstandard Fock space of inertial lines. It implements a causal absorptive instrument and the mass-linear first moment in a ballistic slow-velocity limit.

One-particle translation momenta are spacelike or zero and position commutes with velocity. With no interventions the flash process is a mixture of independent proper-time decays conditional on the initial line configuration. The first moment depends only on the one-body diagonal. The slow limit gives drift with loss and lacks Schrödinger dispersion. Each recorded quantum leaves the active field. This realizes a conditional detection update but does not recover the GPSL post-flash state.

Transfer removes an active quantum. This gives the requested rate without reproducing the GPSL posterior, persistent matter or gravitational feedback. A requirement of positive-spectrum Wightman matter would change the problem.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
